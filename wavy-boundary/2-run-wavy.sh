#!/bin/bash

echo "Compiling..."
qcc wavy.c -o wavy -O2 -L$BASILISK/gl -lglutils -lfb_tiny -lm

if [[ "$?" -ne 0 ]]; then
    echo "Compilation error"
    exit 1
fi

echo "Removing old data..."
directories=("interface movies")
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
./wavy


