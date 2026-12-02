#!/bin/sh

if [ $# -ne 1 ]; then
    echo "Usage : RunCFTForCondor_analysis-tools.sh [RUN#]"
    exit 1
fi

RUNNUM=$1
# RUNNUM=101

ANADIR=$(cd $(dirname $0); pwd)/..
DATADIR=$ANADIR/data
ROOTDIR=/group/had/sks/HYPS/param-maker_out/rootfile

cd $ANADIR

IN_FILE=run$RUNNUM.dat
echo cp $DATADIR/$IN_FILE\.gz $DATADIR/tmp/
cp -f $DATADIR/$IN_FILE\.gz $DATADIR/tmp/

BIN=analysCFT

#if [ -f conf/analyzer.conf.CFT.$RUNNUM ]
#then
#    CONF_FILE=conf/analyzer.conf.CFT.$RUNNUM
#else
#    CONF_FILE=conf/analyzer.conf.CFT
#fi
CONF_FILE=$ANADIR/../param-sim/conf/geant4_hyps.conf
ROOT_FILE=run$RUNNUM\_ana.root
# ROOT_FILE=run$RUNNUM\_ana\_100.root

echo gzip -d $DATADIR/tmp/$IN_FILE\.gz
gzip -d $DATADIR/tmp/$IN_FILE\.gz

echo ./bin/$BIN  $CONF_FILE  $DATADIR/tmp/$IN_FILE $ROOTDIR/$ROOT_FILE
./bin/$BIN  $CONF_FILE  $DATADIR/tmp/$IN_FILE $ROOTDIR/$ROOT_FILE

echo rm -f $DATADIR/tmp/$IN_FILE
rm -f $DATADIR/tmp/$IN_FILE
