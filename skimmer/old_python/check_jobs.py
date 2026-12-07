#!/usr/bin/env python3
"""Report skim job status and write a resubmission list.

  check_jobs.py <jobs_file> [--resubmit resub.txt] [--deep]

A job counts as done when its output file exists. With --deep, each output is also opened
and its exposure-tree entries are checked against the input entries recorded in meta/skim_info.
Jobs that are not done and not queued (per condor_q) go to the resubmission list.
"""
import argparse
import json
import os
import subprocess


def queued_tags():
    try:
        out = subprocess.run(["condor_q", "-af", "Args"], capture_output=True, text=True, timeout=120).stdout
    except Exception:
        return set()
    return {line.split()[3] for line in out.splitlines() if len(line.split()) >= 6}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("jobs")
    ap.add_argument("--resubmit", default="")
    ap.add_argument("--deep", action="store_true")
    a = ap.parse_args()

    jobs = [l.split() for l in open(a.jobs) if l.strip()]
    q = queued_tags()
    done, bad, running, missing = [], [], [], []
    if a.deep:
        import uproot
    for j in jobs:
        lane, group, tag, lst, outf = j
        if os.path.exists(outf):
            if a.deep:
                try:
                    with uproot.open(outf) as f:
                        info = json.loads(str(f["meta/skim_info"]))
                        ok = f["exposure"].num_entries == info["input_entries"]
                except Exception:
                    ok = False
                (done if ok else bad).append(j)
            else:
                done.append(j)
        elif tag in q:
            running.append(j)
        else:
            missing.append(j)
    print(f"{a.jobs}: {len(jobs)} jobs: {len(done)} done, {len(running)} queued, "
          f"{len(missing)} missing, {len(bad)} bad")
    if a.resubmit:
        with open(a.resubmit, "w") as f:
            for j in missing + bad:
                f.write(" ".join(j) + "\n")
        print(f"wrote {len(missing) + len(bad)} jobs to {a.resubmit}")


if __name__ == "__main__":
    main()
