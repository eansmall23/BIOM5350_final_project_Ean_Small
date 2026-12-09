#!/usr/bin/env python3
"""
Step 2 — superpose the VHH set on the *framework only* and quantify the CDRs.

Superposing on framework beta-sandwich CAs (not whole chains) is the important
detail: if you fit on everything, a long CDR3 drags the fit and the loop
variation you are trying to see gets smeared into the framework. Fitting on
framework alone puts every structure in one common domain frame, so CDR spread
is read directly.

Because the inputs are IMGT-numbered, framework correspondence is by residue
number rather than by sequence alignment, which is exact even at low identity.

    python src/superpose_vhh.py --vhh-dir results/vhh --out results

QC (a chain is dropped if any applies):
  * fewer than --min-framework-pairs framework CA shared with the reference
  * robust framework RMSD > --max-framework-rmsd
  * FR4 displaced: >= 50% of FR4 CA (IMGT 118-128) more than --fr4-cutoff A
    from the reference after the fit -- domain-swapped / strand-exchanged
    crystal forms, which the outlier-rejecting fit otherwise hides

Outputs
    results/aligned/<id>.pdb          superposed coordinates (QC passes only)
    results/superposition_qc.csv      every chain: pass/fail + reason
    results/alignment_rmsd.csv        framework RMSD + CDR3 reach per structure
    results/cdr_position_spread.csv   per-IMGT-position CA scatter across ensemble
"""

import argparse
import csv
import glob
import os
import sys
from collections import defaultdict

import numpy as np
from Bio.PDB import PDBIO, PDBParser

FR_RANGES = [(1, 26), (39, 55), (66, 104), (118, 128)]
CDR_RANGES = {"CDR1": (27, 38), "CDR2": (56, 65), "CDR3": (105, 117)}
FR_POS = {n for lo, hi in FR_RANGES for n in range(lo, hi + 1)}
CDR_POS = {n for lo, hi in CDR_RANGES.values() for n in range(lo, hi + 1)}


def ca_map(chain):
    """{(imgt_number, icode): CA atom} for one chain."""
    out = {}
    for res in chain:
        het, resseq, icode = res.id
        if het.strip() or "CA" not in res:
            continue
        out[(resseq, icode)] = res["CA"]
    return out


def in_range(key, positions):
    return key[0] in positions


def robust_superpose(mob_ca, ref_ca, positions, min_pairs=40,
                     schedule=(8.0, 4.0, 3.0, 2.5, 2.0), core_floor=35):
    """Framework fit with iterative outlier rejection.

    A plain all-pairs fit is not safe here. Some depositions carry a C-terminal
    tag or fusion that hmmalign pushes into the FR4 match states (IMGT
    118-128); those residues then sit 20-60 A from the real strand and wreck
    the fit (observed: 19 A RMSD where a structural aligner gets 0.7 A).
    Rejecting divergent pairs and refitting removes them without needing to
    special-case the numbering.

    Returns (rotation, translation, rmsd_core, n_core, n_start).
    """
    shared = sorted(k for k in mob_ca if k in ref_ca and k[0] in positions)
    if len(shared) < min_pairs:
        return None
    def xyz(v):
        # accepts a Bio.PDB Atom or a bare coordinate triple
        return np.asarray(getattr(v, "coord", v), dtype=float)

    keep = list(shared)
    R = t = None
    rmsd = float("nan")

    def fit(keys):
        P = np.array([xyz(mob_ca[k]) for k in keys], dtype=float)
        Q = np.array([xyz(ref_ca[k]) for k in keys], dtype=float)
        pc, qc = P.mean(axis=0), Q.mean(axis=0)
        U, _S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
        d = np.sign(np.linalg.det(Vt.T @ U.T))
        rot = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
        tr = qc - rot @ pc
        return rot, tr

    # Graduated rejection. A single tight cutoff fails on the pathological
    # cases: when the starting fit is dominated by a runaway C-terminal tag,
    # *every* pair looks bad, rejection hits the floor, and the bad fit is
    # kept. Loosening first, then tightening, lets the true core emerge.
    for cutoff in schedule:
        R, t = fit(keep)
        dev = {k: float(np.linalg.norm((R @ xyz(mob_ca[k])) + t
                                       - xyz(ref_ca[k])))
               for k in keep}
        # Narrow monotonically: only ever drop pairs, never re-admit ones an
        # earlier (looser) cycle already rejected, or a later good fit can pull
        # the bad tail back in and the final RMSD is computed over it again.
        survivors = [k for k in keep if dev[k] <= cutoff]
        if len(survivors) >= core_floor:
            keep = survivors
        else:
            keep = sorted(keep, key=lambda k: dev[k])[:core_floor]

    R, t = fit(keep)
    P = np.array([xyz(mob_ca[k]) for k in keep], dtype=float)
    Q = np.array([xyz(ref_ca[k]) for k in keep], dtype=float)
    rmsd = float(np.sqrt((((R @ P.T).T + t - Q) ** 2).sum(axis=1).mean()))
    return R, t, rmsd, len(keep), len(shared)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vhh-dir", required=True)
    ap.add_argument("--out", default="results")
    ap.add_argument("--fr4-cutoff", type=float, default=3.0)
    ap.add_argument("--reference", default=None,
                    help="id to use as reference frame (default: the structure "
                         "with the most modelled framework positions)")
    ap.add_argument("--min-framework-pairs", type=int, default=60)
    ap.add_argument("--max-framework-rmsd", type=float, default=2.0,
                    help="QC gate: drop structures whose robust framework fit "
                         "still exceeds this, rather than letting a badly "
                         "numbered chain pollute the ensemble statistics")
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(args.vhh_dir, "*.pdb")))
    if not files:
        sys.exit(f"no .pdb files in {args.vhh_dir}")

    parser = PDBParser(QUIET=True)
    structures = {}
    for path in files:
        tag = os.path.basename(path)[:-4]
        try:
            st = parser.get_structure(tag, path)
            chain = next(next(st.get_models()).get_chains())
        except Exception as exc:                       # noqa: BLE001
            print(f"  ! skip {tag}: {exc}", file=sys.stderr)
            continue
        structures[tag] = (st, chain, ca_map(chain))

    if not structures:
        sys.exit("nothing parsed")

    # --- reference frame ---------------------------------------------------
    if args.reference and args.reference in structures:
        ref_tag = args.reference
    else:
        ref_tag = max(structures,
                      key=lambda t: sum(1 for k in structures[t][2]
                                        if in_range(k, FR_POS)))
    ref_ca = structures[ref_tag][2]
    print(f"reference: {ref_tag}")

    # Paratope axis, defined once in the reference frame: framework centroid
    # -> CDR centroid. After superposition this axis is common to all, so
    # projection along it measures how far a loop reaches off the domain.
    fr_ref = np.array([a.coord for k, a in ref_ca.items() if in_range(k, FR_POS)])
    cdr_ref = np.array([a.coord for k, a in ref_ca.items() if in_range(k, CDR_POS)])
    fr_centroid = fr_ref.mean(axis=0)
    axis = cdr_ref.mean(axis=0) - fr_centroid
    axis /= np.linalg.norm(axis)

    aligned_dir = os.path.join(args.out, "aligned")
    os.makedirs(aligned_dir, exist_ok=True)
    io = PDBIO()

    rows, qc = [], []
    spread = defaultdict(list)       # imgt position -> list of CA coords

    for tag, (st, chain, cas) in structures.items():
        fit = robust_superpose(cas, ref_ca, FR_POS,
                               min_pairs=args.min_framework_pairs)
        if fit is None:
            n = sum(1 for k in cas if k in ref_ca and in_range(k, FR_POS))
            print(f"  - {tag}: only {n} framework pairs, skipped",
                  file=sys.stderr)
            qc.append((tag, "fail", f"only {n} shared framework CA", ""))
            continue
        R, t, fr_rmsd, n_core, n_start = fit
        if fr_rmsd > args.max_framework_rmsd:
            print(f"  - {tag}: framework fit {fr_rmsd:.2f} A exceeds "
                  f"{args.max_framework_rmsd} A, dropped (QC)", file=sys.stderr)
            qc.append((tag, "fail", "framework RMSD too high", round(fr_rmsd, 3)))
            continue
        for atom in st.get_atoms():
            atom.coord = (R @ np.asarray(atom.coord, dtype=float)) + t

        # recompute coords after the transform
        cas = ca_map(chain)
        fr4 = [k for k in ref_ca if 118 <= k[0] <= 128 and k in cas]
        if fr4 and np.mean([np.linalg.norm(cas[k].coord - ref_ca[k].coord)
                            > args.fr4_cutoff for k in fr4]) >= 0.5:
            print(f"  - {tag}: FR4 displaced from reference (domain swap?), "
                  "dropped (QC)", file=sys.stderr)
            qc.append((tag, "fail", "FR4 displaced (domain swap)",
                       round(fr_rmsd, 3)))
            continue
        qc.append((tag, "pass", "", round(fr_rmsd, 3)))
        cdr3 = [(k, a) for k, a in cas.items() if 105 <= k[0] <= 117]
        if cdr3:
            proj = [float(np.dot(a.coord - fr_centroid, axis)) for _k, a in cdr3]
            reach = max(proj)
            apex = cdr3[int(np.argmax(proj))][0]
        else:
            reach, apex = float("nan"), None

        for k, a in cas.items():
            if in_range(k, FR_POS) or in_range(k, CDR_POS):
                spread[k].append(a.coord)

        io.set_structure(st)
        io.save(os.path.join(aligned_dir, f"{tag}.pdb"))

        rows.append({
            "id": tag,
            "framework_pairs": n_start,
            "framework_core_pairs": n_core,
            "framework_rmsd_to_ref": round(fr_rmsd, 3),
            "CDR3_len_modelled": len(cdr3),
            "CDR3_reach_along_paratope_axis": round(reach, 2),
            "CDR3_apex_imgt": f"{apex[0]}{apex[1].strip()}" if apex else "",
        })

    rmsd_csv = os.path.join(args.out, "alignment_rmsd.csv")
    with open(rmsd_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # --- per-position CA scatter ------------------------------------------
    spread_csv = os.path.join(args.out, "cdr_position_spread.csv")
    n = len(rows)
    with open(spread_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["imgt_position", "insertion", "region", "n_structures",
                    "occupancy", "ca_scatter_angstrom"])
        for (num, icode) in sorted(spread):
            coords = np.array(spread[(num, icode)])
            if len(coords) < 2:
                continue
            centroid = coords.mean(axis=0)
            scatter = float(np.sqrt(((coords - centroid) ** 2).sum(axis=1).mean()))
            region = "framework"
            for name, (lo, hi) in CDR_RANGES.items():
                if lo <= num <= hi:
                    region = name
            w.writerow([num, icode.strip(), region, len(coords),
                        round(len(coords) / n, 3), round(scatter, 2)])

    with open(os.path.join(args.out, "superposition_qc.csv"), "w",
              newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["id", "qc", "reason", "framework_rmsd"])
        w.writerows(sorted(qc))
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from fetch_sabdab_vhh import update_counts
    update_counts(args.out, qc_pass=len(rows), qc_reference=ref_tag)

    fr_rmsds = [r["framework_rmsd_to_ref"] for r in rows]
    print(f"{len(rows)} structures superposed -> {aligned_dir}")
    print(f"framework RMSD to reference: median "
          f"{sorted(fr_rmsds)[len(fr_rmsds) // 2]:.2f} A  max {max(fr_rmsds):.2f} A")
    print(f"tables -> {rmsd_csv}, {spread_csv}")


if __name__ == "__main__":
    main()
