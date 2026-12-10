#!/bin/bash
# Create a JETPHOX work directory from the PPG12 build's template card.
# usage: setup_run.sh <workname> <hadron: 0 | 197079> <npdf: 0 | 6> <scale cm, e.g. 1.0D0>
#                     <ptmin> <ptmax> <nevents> <seed> <contrib: dir,onef> <HO: FALSE,FALSE | TRUE,TRUE>
#                     [calls_2to2 (default 1000000)] [pdfset (default CT18NLO)] [pdf error members TRUE|FALSE (default FALSE)] [iso Etmax (default 4.0D0)]
# Sources come read-only from PPG12's build /sphenix/user/shuhangli/jetphox/newbuild/jetphox_1.3.1_4 (NLO/README.md).
# The work area $AUAU_JETPHOX_WORK (default: the current directory) holds private copies of its basesv5.1/ frag/ pdfa/
# src/, the ntuple directory pawres/, the helper PDF set lhapdf_custom/ (make_custom_set.py) and one directory per run.
set -e
ORIG=/sphenix/user/shuhangli/jetphox/newbuild/jetphox_1.3.1_4/working
BASE=${AUAU_JETPHOX_WORK:-$PWD}
W=$BASE/$1
for d in basesv5.1 frag pdfa src; do [ -e $BASE/$d ] || cp -r $ORIG/../$d $BASE/; done
mkdir -p $BASE/pawres
H=$2; NPDF=$3; CM=$4; PTMIN=$5; PTMAX=$6; NEVT=$7; SEED=$8; CONTRIB=$9; HO=${10}
CALLS=${11:-1000000}
PDFSET=${12:-CT18NLO}
PDFERR=${13:-FALSE}
ETMAX=${14:-4.0D0}
mkdir -p $W
for f in add.f90 debut.pl Histo_equi.pm Histo_nonequi.pm Makefile param_histo.indat Patron.pm start.pl with_number.pl; do
  cp $ORIG/$f $W/
done
sed -e "38s/.*/$1/" \
    -e "42s|.*|../pawres|" \
    -e "48s/.*/ntuple/" \
    -e "58s/.*/$H/" \
    -e "62s/.*/$H/" \
    -e "80s/.*/$PDFSET/" \
    -e "83s/.*/0/" \
    -e "87s/.*/$PDFERR/" \
    -e "100s/.*/$NPDF/" \
    -e "156s/.*/0200/" \
    -e "169s/.*/4/" \
    -e "173s/.*/$CM/" -e "177s/.*/$CM/" -e "181s/.*/$CM/" \
    -e "230s/.*/$CONTRIB/" \
    -e "241s/.*/$HO/" \
    -e "248s/.*/TRUE/" \
    -e "290s/.*/0.7D0/" -e "294s/.*/-0.7D0/" \
    -e "298s/.*/${PTMAX}.D0/" -e "302s/.*/${PTMIN}.D0/" \
    -e "315s/.*/1/" -e "327s/.*/0.3D0/" -e "339s/.*/$ETMAX/" \
    -e "398s/.*/$NEVT/" -e "401s/.*/$SEED/" \
    -e "421s/.*/$CALLS/" \
    $ORIG/parameter.indat > $W/parameter.indat
diff $ORIG/parameter.indat $W/parameter.indat || true
