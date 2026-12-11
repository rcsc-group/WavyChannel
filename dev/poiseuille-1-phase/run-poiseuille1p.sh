#!/bin/bash

echo "Compiling..."
qcc -g -Wall -O2 poiseuille.c -o poiseuille -lm -L$BASILISK/gl -lglutils -lfb_tiny -disable-dimensions

if [[ "$?" -ne 0 ]]; then
    echo "Compilation error"
    exit 1
fi

echo "Running..."
./poiseuille


