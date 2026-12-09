#!/usr/bin/env python3
"""
Step 1 (SAbDab2 route) — download single-domain antibody structures and apply
IMGT numbering locally.

Replaces the older plan of downloading SAbDab's pre-numbered PDB files: SAbDab2
(the 2.x rewrite) serves cropped mmCIF in author numbering and no longer offers
IMGT/Chothia-renumbered coordinates, so the numbering has to be done here.

Numbering method, and why not ANARCI: ANARCI installs from PyPI but its
hmmscan-output parser is broken against HMMER 3.4 (the only version on PyPI) --
Bio.SearchIO returns query_start=None and it dies. HMMER itself is fine, and
ANARCI's own HMMs are built on an IMGT-gapped alignment with exactly 128 match
states, so match state i == IMGT position i. So we use `hmmalign` directly
against one of those HMMs and read the numbering off the Stockholm RF line.
Validated against SAbDab's own CDR annotations -- see --validate.

    python src/fetch_sabdab_vhh.py --summary data/sd_summary.tsv --out results \
        --method XRAY --max-resolution 2.5 --nonredundant
"""

import argparse
import csv
import gzip
import io
import json
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net import stop_if_certificate_error  # noqa: E402  (also sets up HTTPS)

API = "https://sabdab.opig.stats.ox.ac.uk/api/download/structures"
# IMGT-gapped profile HMMs from ANARCI (BSD-3; Dunbar & Deane 2016). The one
# used here (alpaca_H) is bundled in data/hmm/, so ANARCI need not be installed.
HMM_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                       "data", "hmm")

FR_RANGES = [(1, 26), (39, 55), (66, 104), (118, 128)]
CDR_RANGES = {"CDR1": (27, 38), "CDR2": (56, 65), "CDR3": (105, 117)}
HALLMARK_POS = [42, 49, 50, 52]

AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U", "PYL": "O",
}


# --------------------------------------------------------------- selection ---
def resolution(row):
    try:
        return float(row["resolution"])
    except (TypeError, ValueError):
        return 99.0


def select(rows, sd_type, method, max_res, nonredundant):
    sel = [r for r in rows if r["type"] == sd_type]
    if method:
        sel = [r for r in sel if r["method"] == method]
    if max_res is not None:
        sel = [r for r in sel if resolution(r) <= max_res]
    if nonredundant:
        best = {}
        for r in sel:
            key = (r["CDR-H1"], r["CDR-H2"], r["CDR-H3"])
            if key not in best or resolution(r) < resolution(best[key]):
                best[key] = r
        sel = list(best.values())
    return sel


def update_counts(out_dir, **kw):
    """Merge step counts into <out>/pipeline_counts.json (used by the
    workflow schematic and the README's filtering table)."""
    path = os.path.join(out_dir, "pipeline_counts.json")
    counts = json.load(open(path)) if os.path.exists(path) else {}
    counts.update(kw)
    with open(path, "w") as fh:
        json.dump(counts, fh, indent=2)


# ---------------------------------------------------------------- download ---
def cif_name(r):
    return f"{r['PDB']}_{r['Hchain']}_+_ab.cif"


def download(rows, cif_dir, batch=100, retries=4):
    """Fetch SAbDab's cropped mmCIFs in batches. Files already in cif_dir are
    kept (so an interrupted run resumes); failed batches are retried with
    back-off, and the run stops if anything is still missing -- an
    incomplete download must never silently shrink the dataset."""
    os.makedirs(cif_dir, exist_ok=True)
    todo = [r for r in rows if not os.path.exists(os.path.join(cif_dir, cif_name(r)))]
    print(f"  {len(rows) - len(todo)} already downloaded, {len(todo)} to fetch")
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        body = {"structures": [
            {"pdb_id": r["PDB"],
             "antibody_instances": [{"heavy_chain": r["Hchain"]}]}
            for r in chunk]}
        for attempt in range(1, retries + 1):
            req = urllib.request.Request(
                API, data=json.dumps(body).encode(),
                headers={"Content-Type": "application/json"}, method="POST")
            try:
                with urllib.request.urlopen(req, timeout=600) as resp:
                    blob = resp.read()
                break
            except Exception as exc:                        # noqa: BLE001
                stop_if_certificate_error(exc)
                print(f"  ! batch {i // batch + 1} attempt {attempt} failed: "
                      f"{exc}", file=sys.stderr)
                time.sleep(15 * attempt)
        else:
            continue
        with tarfile.open(fileobj=io.BytesIO(blob)) as tar:
            for m in tar.getmembers():
                if not m.name.endswith(".cif.gz"):
                    continue
                name = os.path.basename(m.name)[:-3]
                with tar.extractfile(m) as fh:
                    data = gzip.decompress(fh.read())
                with open(os.path.join(cif_dir, name), "wb") as out:
                    out.write(data)
        print(f"  batch {i // batch + 1}/{-(-len(todo) // batch)} done")
    missing = [r for r in rows if not os.path.exists(os.path.join(cif_dir, cif_name(r)))]
    if missing:
        sys.exit(f"{len(missing)} of {len(rows)} structures could not be "
                 f"downloaded (e.g. {', '.join(cif_name(r) for r in missing[:5])}). "
                 "Re-run the same command to resume.")
    return len(rows)


# ------------------------------------------------------------- cif parsing ---
def parse_cif_atoms(path):
    """Minimal _atom_site reader -> list of dicts, model 1, first altloc."""
    cols, rows, in_loop = [], [], False
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("_atom_site."):
                cols.append(line.split(".", 1)[1].strip())
                in_loop = True
                continue
            if in_loop:
                if line.startswith(("ATOM", "HETATM")):
                    parts = line.split()
                    if len(parts) == len(cols):
                        rows.append(dict(zip(cols, parts)))
                elif line.startswith("#") or line.startswith("loop_"):
                    if rows:
                        break
    out = []
    for r in rows:
        if r.get("pdbx_PDB_model_num", "1") != "1":
            continue
        if r.get("label_alt_id", ".") not in (".", "?", "A"):
            continue
        comp = r.get("label_comp_id", "")
        if comp.upper() not in AA3TO1:
            continue
        out.append(r)
    return out


def residues_in_order(atoms, chain):
    """[(auth_seq_id, ins_code, resname, [atoms])] for one chain, file order."""
    seen, order = {}, []
    for a in atoms:
        if a.get("auth_asym_id") != chain:
            continue
        key = (a.get("auth_seq_id"), a.get("pdbx_PDB_ins_code", "?"))
        if key not in seen:
            seen[key] = {"resname": a["label_comp_id"], "atoms": []}
            order.append(key)
        seen[key]["atoms"].append(a)
    return [(k[0], k[1], seen[k]["resname"], seen[k]["atoms"]) for k in order]


# ----------------------------------------------------------- IMGT numbering ---
def ensure_hmm(model, workdir=None):
    """Path to the bundled IMGT profile HMM for `model` (e.g. alpaca_H)."""
    hmm = os.path.join(HMM_DIR, f"{model}.hmm")
    if not os.path.exists(hmm):
        sys.exit(f"HMM {hmm} not found (bundled models: "
                 f"{', '.join(os.listdir(HMM_DIR))})")
    return hmm


def parse_stockholm(path):
    """-> (names->aligned seq, RF string). Accumulates across blocks."""
    seqs, rf = {}, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("#=GC RF"):
                rf.append(line.split()[-1])
            elif not line or line.startswith(("#", "//")):
                continue
            else:
                parts = line.split()
                if len(parts) == 2:
                    seqs.setdefault(parts[0], []).append(parts[1])
    return ({k: "".join(v) for k, v in seqs.items()}, "".join(rf))


def imgt_from_alignment(aligned, rf):
    """Map each ungapped residue to (imgt_position, insertion_code).

    RF 'x' marks a match state == IMGT position; '.' marks an insert column.
    Residues before position 1 or inserted past 128 are outside the V domain
    (expression tags, linkers) and are dropped by returning None for them.
    """
    out, pos, ins_n = [], 0, 0
    for ch, flag in zip(aligned, rf):
        if flag == "x":
            pos += 1
            ins_n = 0
            if ch not in "-.":
                out.append((pos, ""))
        else:
            if ch not in "-.":
                if pos == 0 or pos >= 128:
                    out.append(None)          # outside the domain
                else:
                    out.append((pos, chr(ord("A") + ins_n)))
                    ins_n += 1
    return out


def number_all(seq_by_tag, hmm, workdir):
    """One hmmalign call for every chain."""
    fa = os.path.join(workdir, "all.fa")
    with open(fa, "w") as fh:
        for tag, seq in seq_by_tag.items():
            fh.write(f">{tag}\n{seq}\n")
    sto = os.path.join(workdir, "all.sto")
    # Deliberately NOT --trim. With --trim, hmmalign DROPS residues outside the
    # aligned region (e.g. a leading cloning-artifact Ser), so the returned
    # numbering list is shorter than the residue list and every downstream
    # zip(residues, numbering) shifts by one -- silently, with no error, which
    # corrupted ~18% of chains before this was caught by cross-checking CDRs
    # against SAbDab's annotation. Untrimmed, terminal residues land in insert
    # columns and imgt_from_alignment returns None for them, preserving a
    # strict 1:1 correspondence.
    subprocess.run(["hmmalign", "-o", sto, hmm, fa],
                   check=True, capture_output=True)
    aligned, rf = parse_stockholm(sto)
    out = {}
    for tag, seq in seq_by_tag.items():
        if tag not in aligned:
            continue
        nums = imgt_from_alignment(aligned[tag], rf)
        if len(nums) != len(seq):
            # Never silently proceed: the whole pipeline assumes positional
            # correspondence between residues and numbering.
            raise RuntimeError(
                f"{tag}: numbering length {len(nums)} != sequence length "
                f"{len(seq)} -- residue/numbering correspondence broken")
        out[tag] = nums
    return out


# ------------------------------------------------------------- PDB writing ---
def write_pdb(path, residues, numbering, chain="A"):
    serial = 1
    with open(path, "w") as fh:
        for (_auth, _ins, resname, atoms), num in zip(residues, numbering):
            if num is None:
                continue
            pos, icode = num
            for a in atoms:
                name = a["label_atom_id"].strip('"')
                nm = f" {name:<3s}" if len(name) < 4 else name
                fh.write(
                    f"ATOM  {serial:5d} {nm}{'':1s}{resname:>3s} {chain}"
                    f"{pos:4d}{icode:1s}   "
                    f"{float(a['Cartn_x']):8.3f}{float(a['Cartn_y']):8.3f}"
                    f"{float(a['Cartn_z']):8.3f}"
                    f"{1.00:6.2f}{float(a.get('B_iso_or_equiv', 0) or 0):6.2f}"
                    f"          {a['type_symbol']:>2s}\n")
                serial += 1
        fh.write("END\n")


def region_seq(residues, numbering, lo, hi):
    pairs = [(num, AA3TO1.get(r[2].upper(), "X"))
             for r, num in zip(residues, numbering) if num is not None]
    pairs.sort(key=lambda t: (t[0][0], t[0][1]))
    return "".join(a for (p, _i), a in pairs if lo <= p <= hi)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--summary", required=True)
    ap.add_argument("--out", default="results")
    ap.add_argument("--sd-type", default="SD-H",
                    help="SD-H (VHH/nanobody), SD-L, or VNAR")
    ap.add_argument("--method", default="XRAY")
    ap.add_argument("--max-resolution", type=float, default=2.5)
    ap.add_argument("--nonredundant", action="store_true")
    ap.add_argument("--hmm-model", default="alpaca_H",
                    help="which ANARCI HMM to number against; IMGT positions "
                         "are common to all of them")
    ap.add_argument("--batch", type=int, default=100)
    ap.add_argument("--skip-download", action="store_true")
    ap.add_argument("--validate", action="store_true",
                    help="check derived CDRs against SAbDab's own annotation")
    args = ap.parse_args()

    rows = list(csv.DictReader(open(args.summary)))
    sel = select(rows, args.sd_type, args.method,
                 args.max_resolution, args.nonredundant)
    print(f"{len(rows)} instances -> {len(sel)} selected "
          f"({args.sd_type}, {args.method}, <={args.max_resolution}A"
          f"{', non-redundant' if args.nonredundant else ''})")

    cif_dir = os.path.join(args.out, "cif")
    if not args.skip_download:
        n = download(sel, cif_dir, args.batch)
        print(f"downloaded {n} cif files")

    work = tempfile.mkdtemp(prefix="vhhnum_")
    hmm = ensure_hmm(args.hmm_model, work)

    # gather sequences
    by_tag, parsed = {}, {}
    for r in sel:
        tag = f"{r['PDB'].replace('pdb_0000', '')}_{r['Hchain']}"
        cif = os.path.join(cif_dir, cif_name(r))
        if not os.path.exists(cif):
            continue
        residues = residues_in_order(parse_cif_atoms(cif), r["Hchain"])
        if len(residues) < 80:
            continue
        seq = "".join(AA3TO1.get(x[2].upper(), "X") for x in residues)
        by_tag[tag] = seq
        parsed[tag] = (r, residues)
    print(f"parsed {len(by_tag)} chains")

    numbering = number_all(by_tag, hmm, work)
    print(f"numbered {len(numbering)} chains")

    vhh_dir = os.path.join(args.out, "vhh")
    os.makedirs(vhh_dir, exist_ok=True)
    records, mismatches = [], 0
    for tag, nums in numbering.items():
        r, residues = parsed[tag]
        cdrs = {n: region_seq(residues, nums, lo, hi)
                for n, (lo, hi) in CDR_RANGES.items()}
        if args.validate:
            for n, col in (("CDR1", "CDR-H1"), ("CDR2", "CDR-H2"),
                           ("CDR3", "CDR-H3")):
                ref = r[col]
                # SAbDab reports the CDR of the full construct; a structure
                # with unmodelled loop residues will legitimately be shorter.
                if ref and cdrs[n] and cdrs[n] not in ref:
                    mismatches += 1
                    break
        pos_map = {}
        for res, num in zip(residues, nums):
            if num is not None and num[1] == "":
                pos_map[num[0]] = AA3TO1.get(res[2].upper(), "X")
        out_pdb = os.path.join(vhh_dir, f"{tag}.pdb")
        write_pdb(out_pdb, residues, nums)
        records.append({
            "id": tag, "pdb": r["PDB"], "chain": r["Hchain"],
            "resolution": r["resolution"], "method": r["method"],
            "antigen_type": r["antigen_type"],
            "antigen_name": r["antigen_name"][:80],
            "organism": r["heavy_species"] or r["organism"],
            "CDR1": cdrs["CDR1"], "CDR1_len": len(cdrs["CDR1"]),
            "CDR2": cdrs["CDR2"], "CDR2_len": len(cdrs["CDR2"]),
            "CDR3": cdrs["CDR3"], "CDR3_len": len(cdrs["CDR3"]),
            "CDR3_len_sabdab": len(r["CDR-H3"]),
            "hallmark_42_49_50_52": "".join(pos_map.get(p, "-")
                                            for p in HALLMARK_POS),
            "framework_modelled": sum(1 for p in pos_map
                                      for lo, hi in FR_RANGES if lo <= p <= hi),
            "file": out_pdb,
        })

    table = os.path.join(args.out, "vhh_table.csv")
    with open(table, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(records[0].keys()))
        w.writeheader()
        w.writerows(records)
    print(f"{len(records)} IMGT-numbered VHH -> {vhh_dir}\ntable -> {table}")
    if args.validate:
        print(f"CDR cross-check against SAbDab annotation: "
              f"{len(records) - mismatches}/{len(records)} consistent")
    update_counts(args.out, summary_rows=len(rows), selected=len(sel),
                  parsed=len(by_tag), numbered=len(records))
    shutil.rmtree(work, ignore_errors=True)


if __name__ == "__main__":
    main()
