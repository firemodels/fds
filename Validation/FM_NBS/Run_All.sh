#!/bin/bash

# This script runs a set of Validation Cases on a Linux machine with a batch queuing system.
# See the file Validation/Common_Run_All.sh for more information.
export SVNROOT=`pwd`/../..
source $SVNROOT/Validation/Common_Run_All.sh

$QFDS $DEBUG -p 1 $QUEUE -d $INDIR  FM_NBS_Door_BR.fds
$QFDS $DEBUG -p 1 $QUEUE -d $INDIR  FM_NBS_Door_TR1.fds
$QFDS $DEBUG -p 1 $QUEUE -d $INDIR  FM_NBS_Door_TR2.fds
$QFDS $DEBUG -p 9 $QUEUE -d $INDIR  FM_NBS_Test_04.fds
$QFDS $DEBUG -p 9 $QUEUE -d $INDIR  FM_NBS_Test_05.fds
$QFDS $DEBUG -p 6 $QUEUE -d $INDIR  FM_NBS_Test_17.fds
$QFDS $DEBUG -p 6 $QUEUE -d $INDIR  FM_NBS_Test_18.fds
$QFDS $DEBUG -p 6 $QUEUE -d $INDIR  FM_NBS_Test_19.fds
$QFDS $DEBUG -p 6 $QUEUE -d $INDIR  FM_NBS_Test_20.fds
$QFDS $DEBUG -p 6 $QUEUE -d $INDIR  FM_NBS_Test_21.fds
$QFDS $DEBUG -p 6 $QUEUE -d $INDIR  FM_NBS_Test_22.fds
