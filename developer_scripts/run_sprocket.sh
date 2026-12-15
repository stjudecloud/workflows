#!/usr/bin/env bash

set -euo pipefail

usage_and_quit () {
    echo "Runs sprocket with the supplied arguments"
    echo
    echo "Usage: $(basename "$0") [-i <input file>] [-t|-w <task or workflow (respectively) to run>] [path to WDL document] [optional key value pairs]..." 
    exit 1
}

[[ "$#" -eq 0 ]] && usage_and_quit

input_file=""
task=""
wf=""
while getopts "hi:t:w:" option; do
   case $option in
      i)
         input_file=$OPTARG
         ;;
      t)
         task=$OPTARG
         ;;
      w)
         wf=$OPTARG
         ;;
      h)
         usage_and_quit
         ;;
      *)
         echo "ERROR: unrecognized flag"
         echo
         usage_and_quit
         ;;
   esac
done

shift $((OPTIND-1))

wdl=$1; shift;

if [[ $task ]] && [[ $wf ]]; then
   echo "ERROR: both -t and -w cannot be supplied"
   echo
   usage_and_quit
fi
if [ -z "$task" ] && [ -z "$wf" ]; then
   echo "ERROR: -t or -w must be supplied"
   echo
   usage_and_quit
fi

if [[ $task ]]; then
   entrypoint=$task
else
   entrypoint=$wf
fi
sprocket run --output-dir output --target "$entrypoint" "$wdl" ${input_file:+"$input_file"} "$@"
cp output/runs/*/_latest/outputs.json output/outputs.json
