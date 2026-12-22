#!/bin/bash
PDIR=../../../out
CUR=`pwd`
DIR=`basename $CUR`

DDIR=Current_Results
WDIR=$PDIR/$DIR
cp $DDIR/FM_NBS*devc.csv $WDIR
cp $DDIR/FM_NBS*devc_ctrl_log.csv $WDIR
cp $DDIR/FM_NBS*git.txt $WDIR
