"""Step 3 -- buried surface area per CDR, nanobody side.

For every VHH in results/vhh_table.csv that passed superposition QC
(results/superposition_qc.csv):
  1. download the full deposition from RCSB (SAbDab's cropped mmCIFs in
     results/cif/ contain only the nanobody chain -- no antigen),
  2. take the antigen chain(s) SAbDab names for that VHH (column
     `antigen_chain`, '|'-separated),
  3. take the nanobody atoms from results/vhh/<id>.pdb (IMGT-numbered, still in
     the deposition's coordinate frame) and check they match the deposition,
  4. BSA per atom = SASA(nanobody alone) - SASA(nanobody + antigen),
     summed over IMGT regions.

BSA here is the nanobody-side buried area (half of the classical
interface "total BSA"). Antigen-side buried area is reported too.

Radii are element-based (C 1.70, N 1.55, O 1.52, S 1.80, other 1.80),
probe 1.4 A, Lee-Richards via freesasa. Waters and hydrogens are dropped.
Everything else on the antigen chain(s) (glycans, haptens, ions) is kept.

Usage (vhh-bsa env, from the repository root):
  python src/cdr_bsa.py
"""
import argparse
import csv
import gzip
import os
import ssl
import sys
import time
import urllib.request
from collections import defaultdict

import freesasa

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from net import stop_if_certificate_error  # noqa: E402  (also sets up HTTPS)
import numpy as np

REGIONS = {
    "FR1": (1, 26), "CDR1": (27, 38), "FR2": (39, 55), "CDR2": (56, 65),
    "FR3": (66, 104), "CDR3": (105, 117), "FR4": (118, 128),
}
RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "H": 1.10}
WATER = {"HOH", "WAT", "DOD"}
# Default trust store; behind a TLS-inspecting proxy set SSL_CERT_FILE to a
# bundle that includes the proxy's root certificate.
SSL_CTX = ssl.create_default_context(cafile=os.environ.get("SSL_CERT_FILE"))
# (src/net.py has already switched Python to the OS trust store if possible)


def region_of(pos):
    for name, (lo, hi) in REGIONS.items():
        if lo <= pos <= hi:
            return name
    return None


# ------------------------------------------------------------------ I/O ----
def fetch_cif(pdb4, cache):
    os.makedirs(cache, exist_ok=True)
    path = os.path.join(cache, f"{pdb4}.cif.gz")
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return path
    url = f"https://files.rcsb.org/download/{pdb4.upper()}.cif.gz"
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=120, context=SSL_CTX) as r:
                data = r.read()
            with open(path, "wb") as fh:
                fh.write(data)
            return path
        except Exception as e:  # noqa: BLE001
            stop_if_certificate_error(e)
            err = e
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"{pdb4}: download failed: {err}")


def cif_atoms(path, chains, exclude_auth=()):
    """Heavy, non-water atoms of model 1 / first altloc on the given chains
    -> list of (element, xyz, chain).

    SAbDab names polymer antigens by auth_asym_id but non-polymer antigens
    (haptens, ions) by label_asym_id. A requested chain ID is matched on
    auth_asym_id if any polymer (ATOM) record carries it, else on
    label_asym_id."""
    rows = _read_atom_site(path)
    auth_poly = {r["auth_asym_id"] for r in rows if r["group_PDB"] == "ATOM"}
    # label_asym ids belonging to polymers (includes their MSE etc.)
    label_poly = {r["label_asym_id"] for r in rows if r["group_PDB"] == "ATOM"}
    out = []
    for r in rows:
        a, lab = r["auth_asym_id"], r["label_asym_id"]
        if a in exclude_auth and lab in label_poly:
            continue          # the nanobody polymer itself
        if a in chains and a in auth_poly:
            ch = a
        elif (lab in chains and lab not in auth_poly
              and lab not in label_poly):
            ch = lab
        else:
            continue
        out.append((r["el"], r["xyz"], ch))
    return out


def _read_atom_site(path):
    cols, out, in_loop = [], [], False
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("_atom_site."):
                cols.append(line.split(".", 1)[1].strip())
                in_loop = True
                continue
            if not in_loop:
                continue
            if line.startswith(("ATOM", "HETATM")):
                p = line.split()
                if len(p) != len(cols):
                    continue
                r = dict(zip(cols, p))
                if r.get("pdbx_PDB_model_num", "1") != "1":
                    continue
                if r.get("label_alt_id", ".") not in (".", "?", "A"):
                    continue
                if r.get("label_comp_id") in WATER:
                    continue
                el = r.get("type_symbol", "C").upper()
                if el in ("H", "D"):
                    continue
                out.append({"group_PDB": r["group_PDB"],
                            "auth_asym_id": r.get("auth_asym_id"),
                            "label_asym_id": r.get("label_asym_id"),
                            "el": el,
                            "xyz": (float(r["Cartn_x"]), float(r["Cartn_y"]),
                                    float(r["Cartn_z"]))})
            elif out and (line.startswith("#") or line.startswith("loop_")):
                break
    return out


def vhh_atoms(path):
    """IMGT-numbered nanobody atoms -> list of (element, xyz, imgt_pos)."""
    out = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            el = line[76:78].strip().upper() or line[12:16].strip()[0]
            if el in ("H", "D"):
                continue
            out.append((el, (float(line[30:38]), float(line[38:46]),
                             float(line[46:54])), int(line[22:26])))
    return out


def sasa(elements, xyz):
    radii = [RADII.get(e, 1.80) for e in elements]
    coords = np.asarray(xyz, float).ravel().tolist()
    res = freesasa.calcCoord(coords, radii)
    return np.array([res.atomArea(i) for i in range(len(radii))])


# ----------------------------------------------------------------- main ----
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", default="results/vhh_table.csv")
    ap.add_argument("--qc", default="results/superposition_qc.csv")
    ap.add_argument("--summary", default="data/sd_summary.tsv")
    ap.add_argument("--vhh-dir", default="results/vhh")
    ap.add_argument("--out", default="results/bsa")
    ap.add_argument("--cache", default="results/full_cif")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    # SAbDab antigen chain per (pdb, Hchain)
    ag = {}
    with open(args.summary) as fh:
        for r in csv.DictReader(fh):
            if r["type"] != "SD-H":
                continue
            key = (r["PDB"][-4:].lower(), r["Hchain"])
            ag.setdefault(key, r["antigen_chain"])

    rows = list(csv.DictReader(open(args.table)))
    qc = {r["id"]: r for r in csv.DictReader(open(args.qc))}
    out_rows, partner_rows, skipped = [], [], []
    failed_downloads = []
    for i, r in enumerate(rows, 1):
        vid = r["id"]
        if qc.get(vid, {}).get("qc") != "pass":
            why = qc.get(vid, {}).get("reason") or "not superposed"
            skipped.append((vid, f"failed superposition QC: {why}"))
            continue
        pdb4, hch = r["pdb"][-4:].lower(), r["chain"]
        ag_chains = [c.strip() for c in ag.get((pdb4, hch), "").split("|")
                     if c.strip()]
        ag_chains = [c for c in ag_chains if c != hch]
        if not ag_chains:
            skipped.append((vid, "no antigen chain in SAbDab"))
            continue
        try:
            cif = fetch_cif(pdb4, args.cache)
        except RuntimeError as e:
            failed_downloads.append(str(e))
            continue

        nb = vhh_atoms(os.path.join(args.vhh_dir, f"{vid}.pdb"))
        agat = cif_atoms(cif, set(ag_chains), exclude_auth={hch})
        if not agat:
            skipped.append((vid, f"antigen chain(s) {ag_chains} not found"))
            continue

        # sanity: nanobody coords must be in the deposition frame
        dep_nb = cif_atoms(cif, {hch})
        dep_xyz = np.array([a[1] for a in dep_nb])
        probe = np.array([a[1] for a in nb[:: max(1, len(nb) // 20)]])
        if len(dep_xyz) == 0 or np.min(np.linalg.norm(
                dep_xyz[None, :, :] - probe[:, None, :], axis=2),
                axis=1).max() > 0.01:
            skipped.append((vid, "nanobody coords do not match deposition"))
            continue

        nb_el = [a[0] for a in nb]
        nb_xyz = [a[1] for a in nb]
        ag_el = [a[0] for a in agat]
        ag_xyz = [a[1] for a in agat]

        # antigen must not overlap the nanobody (catches chain-ID mix-ups)
        dmin = np.min(np.linalg.norm(np.asarray(nb_xyz)[:, None, :]
                                     - np.asarray(ag_xyz)[None, :, :], axis=2))
        if dmin < 0.5:
            skipped.append((vid, f"antigen atoms overlap nanobody "
                                 f"(min {dmin:.2f} A)"))
            continue

        s_nb = sasa(nb_el, nb_xyz)
        s_ag = sasa(ag_el, ag_xyz)
        s_cx = sasa(nb_el + ag_el, nb_xyz + ag_xyz)
        if np.isnan(s_cx).any() or np.isnan(s_nb).any() or np.isnan(s_ag).any():
            skipped.append((vid, "freesasa returned NaN"))
            continue
        d_nb = s_nb - s_cx[: len(nb)]
        d_ag = s_ag - s_cx[len(nb):]

        per = defaultdict(float)
        for (_el, _xyz, pos), d in zip(nb, d_nb):
            reg = region_of(pos)
            if reg:
                per[reg] += d
        rec = {"id": vid, "pdb": pdb4, "chain": hch,
               "antigen_chains": "|".join(ag_chains),
               "antigen_type": r["antigen_type"],
               "antigen_name": r["antigen_name"],
               "CDR1_len": r["CDR1_len"], "CDR2_len": r["CDR2_len"],
               "CDR3_len": r["CDR3_len"]}
        for reg in REGIONS:
            rec[f"bsa_{reg}"] = round(per[reg], 1)
        rec["bsa_CDRs"] = round(per["CDR1"] + per["CDR2"] + per["CDR3"], 1)
        rec["bsa_framework"] = round(sum(per[k] for k in REGIONS
                                         if k.startswith("FR")), 1)
        rec["bsa_nanobody"] = round(float(d_nb.sum()), 1)
        rec["bsa_antigen"] = round(float(d_ag.sum()), 1)
        rec["bsa_total"] = round(rec["bsa_nanobody"] + rec["bsa_antigen"], 1)
        cdr = sorted(((per[c], c) for c in ("CDR1", "CDR2", "CDR3")),
                     reverse=True)
        rec["top_cdr"], rec["top_bsa"] = cdr[0][1], round(cdr[0][0], 1)
        rec["second_cdr"], rec["second_bsa"] = cdr[1][1], round(cdr[1][0], 1)
        out_rows.append(rec)

        # per antigen chain split (antigen-side buried area per chain)
        by_ch = defaultdict(float)
        for (_el, _xyz, ch), d in zip(agat, d_ag):
            by_ch[ch] += d
        for ch, v in by_ch.items():
            partner_rows.append({"id": vid, "antigen_chain": ch,
                                 "bsa_antigen_side": round(v, 1)})
        if i % 25 == 0:
            print(f"{i}/{len(rows)} done", flush=True)

    if failed_downloads:
        # never let a network hiccup silently drop complexes
        sys.exit(f"{len(failed_downloads)} RCSB downloads failed "
                 f"({failed_downloads[0]} ...). Re-run to resume "
                 f"(downloaded files are cached in {args.cache}).")

    def dump(name, recs):
        with open(os.path.join(args.out, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(recs[0].keys()))
            w.writeheader()
            w.writerows(recs)

    if out_rows:
        dump("cdr_bsa.csv", out_rows)
        dump("cdr_bsa_by_partner.csv", partner_rows)
    with open(os.path.join(args.out, "skipped.tsv"), "w") as fh:
        for vid, why in skipped:
            fh.write(f"{vid}\t{why}\n")
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from fetch_sabdab_vhh import update_counts
    update_counts(os.path.dirname(os.path.normpath(args.out)),
                  with_antigen=len(out_rows))
    print(f"{len(out_rows)} complexes -> {args.out}/cdr_bsa.csv; "
          f"{len(skipped)} skipped (see skipped.tsv)")


if __name__ == "__main__":
    sys.exit(main())
