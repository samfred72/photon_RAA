# external/

`calib/mbdcalo_derive.C` derives the MBD-calorimeter band with the unchanged `derive()` of the producer's
`MbdCaloCoreCut.h`, which is not part of this repository. Copy it here before running that macro:

```
cp <path to the producer's code>/MbdCaloCoreCut.h external/
```

Nothing else in the chain needs it: the analysis reads the band from the YAML that `mbdcalo_derive.C` writes
(`calib/v4/mbdcalo_band.yaml` for version 4).
