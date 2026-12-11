#!/bin/bash

echo "Compiling..."
CC99='mpicc -std=c99' qcc -Wall -O2 -D_MPI=1 wavy.c -o wavy-mpi -lm -L$BASILISK/gl -lglutils -lfb_tiny -disable-dimensions

if [[ "$?" -ne 0 ]]; then
    echo "Compilation error"
    exit 1
fi

if [[ "$#" -gt 0 ]] ; then
    inputfile="$1"
else
    inputfile="input.dat"
fi

if [[ "$#" -gt 1 ]] ; then
    nprocesses="$2"
else
    nprocesses="4"
fi

echo "Running..."
mpirun -np ${nprocesses} ./wavy-mpi ${inputfile}

