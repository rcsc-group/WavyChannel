#!/bin/bash

echo "Compiling..."
CC99='mpicc -std=c99' qcc -O2 -D_MPI=1 wavy.c -o wavy-mpi -lm -L$BASILISK/gl -lglutils -lfb_tiny

if [[ "$?" -ne 0 ]]; then
    echo "Compilation error"
    exit 1
fi

echo "Removing old data..."
directories=("interface" "movies")
for dir in "${directories[@]}" ; do
    if [[ -d "${dir}" ]] ; then
        rm -rf "${dir}"
        mkdir "${dir}"
        echo "Cleared directory ${dir}"
    else
        mkdir "${dir}"
        echo "Made directory ${dir}"
    fi
done

echo "Running..."
if [[ "$#" -ne 0 ]] ; then
    nprocesses="$1"
else
    nprocesses="4"
fi
mpirun -np ${nprocesses} ./wavy-mpi
