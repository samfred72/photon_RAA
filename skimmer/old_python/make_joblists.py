#!/usr/bin/env python3
"""Build skim job lists from the collaborator_v3 RELEASE_MANIFEST.json.

Data lanes: one job per run (the whole run in one output file).
Simulation lanes: one job per --sim-chunk part files.

Writes, under <workdir>/joblists/:
  <lane>/<group>[_cNNNN].txt   input file list for each job
  jobs_<lane>.txt              one line per job: lane group tag listfile outfile
  jobs_all.txt                 every job, in the order of --lanes
and copies the manifest's nominal-analysis exclusions to <outdir>/nominal_analysis_exclusions.json.
"""
import argparse
import json
import os

SRC = "/sphenix/tg/tg01/bulk/jbennett/thesisAna/recoiljets/collaborator_v3"
DATA_LANES = {"auau_data", "pp_data"}
ALL_LANES = ["auau_data", "auau_photon_embedded", "auau_inclusive_embedded",
             "pp_data", "pp_photon_sim", "pp_photon_di", "pp_inclusive_sim", "pp_inclusive_di"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", default=SRC)
    ap.add_argument("--workdir", required=True, help="where joblists/ is written")
    ap.add_argument("--outdir", required=True, help="skim output root directory")
    ap.add_argument("--lanes", default=",".join(ALL_LANES))
    ap.add_argument("--sim-chunk", type=int, default=200, help="part files per simulation job")
    ap.add_argument("--groups", default="", help="comma-separated subset of groups (testing)")
    ap.add_argument("--max-files", type=int, default=0, help="cap files per job (testing)")
    a = ap.parse_args()

    with open(os.path.join(a.src, "RELEASE_MANIFEST.json")) as f:
        man = json.load(f)
    lanes = [l for l in a.lanes.split(",") if l]
    unknown = set(lanes) - set(man["lanes"])
    if unknown:
        raise SystemExit(f"unknown lanes {sorted(unknown)}; manifest has {sorted(man['lanes'])}")
    only = set(g for g in a.groups.split(",") if g)

    jl = os.path.join(a.workdir, "joblists")
    os.makedirs(jl, exist_ok=True)
    os.makedirs(a.outdir, exist_ok=True)
    with open(os.path.join(a.outdir, "nominal_analysis_exclusions.json"), "w") as f:
        json.dump(man["nominal_analysis_exclusions"], f, indent=1)

    every = []
    for lane in lanes:
        groups = sorted((g for g in man["groups"] if g["lane"] == lane), key=lambda g: g["group"])
        if only:
            groups = [g for g in groups if g["group"] in only]
        jobs = []
        for g in groups:
            files = sorted(os.path.join(a.src, g["release_directory"], p["name"]) for p in g["parts"])
            chunk = len(files) if lane in DATA_LANES else a.sim_chunk
            chunks = [files[i:i + chunk] for i in range(0, len(files), chunk)]
            for ic, fl in enumerate(chunks):
                if a.max_files:
                    fl = fl[:a.max_files]
                tag = g["group"] if len(chunks) == 1 else f"{g['group']}_c{ic:04d}"
                os.makedirs(os.path.join(jl, lane), exist_ok=True)
                lst = os.path.join(jl, lane, tag + ".txt")
                with open(lst, "w") as f:
                    f.write("\n".join(fl) + "\n")
                outf = os.path.join(a.outdir, lane, g["group"], f"skim_{tag}.root")
                jobs.append(f"{lane} {g['group']} {tag} {lst} {outf}")
        with open(os.path.join(jl, f"jobs_{lane}.txt"), "w") as f:
            f.write("\n".join(jobs) + ("\n" if jobs else ""))
        every += jobs
        print(f"{lane:26s} {len(groups):5d} groups {len(jobs):6d} jobs")
    with open(os.path.join(jl, "jobs_all.txt"), "w") as f:
        f.write("\n".join(every) + "\n")
    print(f"{'total':26s} {len(every):18d} jobs -> {jl}")


if __name__ == "__main__":
    main()
