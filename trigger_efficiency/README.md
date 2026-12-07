# Au+Au photon trigger efficiency

Runs over the collaborator_v3 Au+Au DATA fat trees (one condor job per run, 2446 runs) and measures the
efficiency of the photon triggers against the minimum-bias reference, as PPG12 (note Eq. 2):

    eff = N(scaled[MB] && live[photon]) / N(scaled[MB])

- MB reference: `MBD N&S >= 2, vtx < 150 cm`
- photon triggers: `Photon 10 GeV + MBD NS >= 2, vtx < 150 cm` (photon10), `Photon 12 GeV + MBD NS >= 2, vtx < 150 cm` (photon12)
- bits are looked up by name in each run's `meta/trigger_selection`; a trigger only counts in runs where it is enabled
- x variables: leading photon-candidate ET (`pho_et`, exists only >= 12 GeV in Au+Au data) and the event's highest EMCal
  cluster energy (`calo_max_cluster_e`, full turn-on); in centrality and for all vertices / |vz| < 60 cm

## Run

    ssh sphnxuser05
    cd /sphenix/user/samfred/projects/photon_raa/trigger_efficiency
    ./build.sh                 # compiles trigeff (only after editing trigeff.cc)
    ./make_jobs.sh             # jobs_auau_data.txt from skimmer/keep_work/joblists/auau_data
    condor_submit trigeff.sub  # outputs: output/runs/<run>.root, logs in logs/
    ./merge.sh                 # -> output/trigeff_auau_merged.root, minus the manifest's excluded runs
    root -b -q make_trigeff.C  # -> output/trigeff_auau.root (TGraphAsymmErrors, Clopper-Pearson 68%)

Outputs are histograms, so they stay here and not on tg.
