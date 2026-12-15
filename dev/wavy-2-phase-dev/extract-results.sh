#!/bin/bash

# Default arguments 
if [[ "$#" -gt 0 ]] ; then
    ziptarg="$1"
else
    ziptarg="fields-avon.zip"
fi
if [[ "$#" -gt 1 ]] ; then
    dirdest="$2"
else
    dirdest="fields"
fi

# Testing to make sure target zip and destination exist
if [[ ! -e "${ziptarg}" ]] ; then
    echo "Extract target ${ziptarg} does not exist, exiting..."
    exit 1
elif [[ ! -d "${dirdest}" ]] ; then
    echo "Destination directory ${dirdest} does not exist, exiting..."
    exit 1
fi

echo "Extracting ${ziptarg} and merging into ${dirdest}"

# Obtaining name of zipped directory (not parameter-specific subdirectories)
iouterdir="$(tar --exclude="*/?*" -tf ${ziptarg})"
outerdir="$(basename ${iouterdir})"
# IFS=$'\n' read -r -d '' -a outerdirs < <( tar --exclude="*/?*" -tf ${ziptarg} && printf '\0' ) # Backup to handle case of multiple directories, rest of script must be modified
echo "Name of outermost directory is ${outerdir}"


echo "Beginning extraction of ${ziptarg}"
tar xzf "${ziptarg}"


echo "Beginning merge into ${dirdest}"
for ipspath in "${outerdir}"/* ; do

    psdir="$(basename ${ipspath})"
    pspath="${dirdest}/${psdir}"

    # Checking if parameter specific directory XX-YYY already exists in destination
    if [[ -d "${pspath}" ]] ; then
        echo "Parameter-specific directory ${pspath} already exists, skipping creation"
    else
        echo "Parameter-specific directory ${pspath} does not exist"
        mkdir "${pspath}"
        echo "Created ${pspath}"
    fi

    echo "Beginning move of ${psdir} simulations"

    declare -i index=0 # Using while loop and incrementing i to prevent expansion of `seq 0 999` every time we move a sim. However, that could be used as a backup
    for isim in "${ipspath}"/* ; do

        # Failsafe
        if [[ "${index}" -ge 20 ]] ; then
            newsim="${pspath}/$(basename ${isim})X"
            echo "Maximum index reached, moving ${isim} to ${newsim} (unsafe, overwrite possible)"
            mv "${isim}" "${newsim}"
        fi

        while [[ "${index}" -lt 20 ]] ; do
            simindex="$(printf "%03d\\n" ${index})"
            if [[ ! -d "${pspath}/${simindex}" ]] ; then
                newsim="${pspath}/${simindex}"
                echo "Moving ${isim} to ${newsim}"
                mv "${isim}" "${newsim}"
                break
            fi

            index+=1
        done

    done

done

echo "All completed, removing extracted directory"
rm -rf "${outerdir}"