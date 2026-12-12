#!/bin/tcsh
# run/job.csh — one job: one fill macro on one file list. Condor runs it; it also runs by hand for a test.
# Usage: tcsh run/job.csh <frozen config> <kind> <list file> <output folder>
#   kind: step1 step3 step4 cw_data cw_sim step7 pp1 pp2
# Output: <output folder>/<list name>.root and <list name>.log
if ( $#argv < 4 ) then
  echo "Usage: tcsh run/job.csh <frozen config> <kind> <list file> <output folder>"
  exit 1
endif
set cfg  = $1
set kind = $2
set list = $3
set odir = $4
source $cfg
source $ISO_SETUP -n new >& /dev/null
cd $ISO_TOP
set name = `basename $list .list`
mkdir -p $odir
set o = $odir/$name.root
set cw = ""
if ( $?ISO_CW_FILE ) then
  set cw = "$ISO_CW_FILE"
endif
switch ( $kind )
  case step1:
    set call = 'data/step1_raw_counts.C("'$list'","'$o'",0,"'$ISO_MASK'","'$ISO_BAND'",-1,'$ISO_VARIANTS')'
    breaksw
  case step3:
    set call = 'data/step3_fill.C("'$list'","'$o'","'$ISO_BAND'")'
    breaksw
  case step4:
    set call = 'data/step4_fill.C("'$list'","'$o'","'$ISO_MASK'","'$ISO_BAND'")'
    breaksw
  case cw_data:
    set call = 'calib/cw_fill.C("'$list'","'$o'",0,"'$ISO_MASK'","'$ISO_BAND'")'
    breaksw
  case cw_sim:
    set call = 'calib/cw_fill.C("'$list'","'$o'",1,"'$ISO_MASK'","'$ISO_BAND'")'
    breaksw
  case step7:
    if ( "$cw" == "" ) then
      echo "ERROR: no ISO_CW_FILE in $cfg (stage 2 sets it)" > $odir/$name.log
      exit 1
    endif
    set call = 'sim/step7_fill.C("'$list'","'$o'","'$ISO_MASK'","'$ISO_BAND'","'$cw'",'$ISO_SMEAR',-1,'$ISO_VARIANTS')'
    breaksw
  case pp1:
    set call = 'pp/pp_step1_counts.C("'$list'","'$o'")'
    breaksw
  case pp2:
    set call = 'pp/pp_step2_sim.C("'$list'","'$o'",-1,'$ISO_PP_ISO_SCALE','$ISO_PP_ISO_SHIFT')'
    breaksw
  default:
    echo "unknown kind $kind"
    exit 1
endsw
root -l -b -q "$call" >& $odir/$name.log
