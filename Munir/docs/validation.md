# Validation

`run/validate.csh <development area> <tag> [runs] [tolerance]` shows that this repository reproduces an earlier pass.
It needs no Condor and runs in minutes to an hour.

1. **Fill macros.** For a few runs from the middle of the earlier run list (default 2) it runs step 1, step 3, step 4 and the
   centrality-weight input, and for the first simulation list step 7 and the centrality-weight input, with the earlier
   pass's mask, band and weights. Each output is compared with the earlier pass's file of the same run or list.
2. **Analysis macros.** On the earlier pass's merged step 1, step 3 and step 7 files it runs step 6, the unfolding and
   step 8 in both schemes. Step 6's per-bin purity must equal the earlier per-bin ABCD solution (relative 10⁻⁴, the
   precision of the fit), and its leakages, raw purity and correction must be identical. The yields themselves change by
   design: the nominal is now the per-bin likelihood yield (no Padé smoothing) with likelihood errors, so the unfolding
   and step 8 are run but not compared.

Every comparison is `tools/compare_outputs.C`: each histogram, in every directory, must exist in both files with the same
binning and the same contents and errors within a relative tolerance (default 10⁻⁹). Output:

```
output/validate_<tag>/validate.txt      one line per comparison, then VALIDATION PASSED or FAILED
output/validate_<tag>/cmp_*.txt         the details of each comparison
```

What changed from the development macros, and why the numbers do not:

| Change | Effect on the numbers |
|---|---|
| the MBD-calo band, JSON metadata reader and tower-mask reader, copied in five or six macros, now in `common/` | none: the same code, tested equal on the version 4 band, mask and metadata |
| include paths, folders, header comments | none |
| default mask argument `""` instead of a path in the development area | none: the scripts always pass the mask |
| `step5_sim.C` not included | its histograms are written again by step 7 fill, which steps 6–8 already read |
| p+p chain in the Au+Au bins, `pp_rebin.C` removed | the reference is measured in the bins of R_AA instead of redistributed from 2 GeV bins; expect changes of about 1–2 % per bin, the same for every class (R_CP unchanged); remake it with `run/pp_reference.csh` |
| bin edges in `common/Binning.h` | none for Au+Au: the same edges as before |
| unfolding in `common/Unfold.h`, shared by Au+Au and p+p; step 8 ratio rewritten | none: the same response, iterations, efficiency and ratio |
| step 6 and p+p step 3: likelihood fit per bin instead of the Padé-smoothed purity and toys | same per-bin purity; the yield is no longer smoothed and its errors include all four regions and the leakages; the p+p reference must be remade with `run/pp_reference.csh` to use the same method |
