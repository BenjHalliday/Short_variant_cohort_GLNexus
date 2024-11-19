#!/bin/bash

#############################################################
# Generates jobs for GLNexus_cohort pipeline                #
#############################################################

# Get base values
export EXEDIR=$(dirname $0)
# get the module names and versions from a module_specifications file
# if in same directory as the pipeline script then look for that first, otherwise can export from the pipeline script (that probably sources a config file)
if [ -f $EXEDIR/module_specifications.sh ]; then
	source $EXEDIR/module_specifications.sh
fi


function usage {
echo -e "\
*************************************
* This script sets up the jobs for  *
* cohorting single sample g.vcf     *
* into a multisample vcf            *
*************************************
*
* usage: $0 options:
*
*********************************
*
*   -h        Print full help/usage information.
*
* Required:
*   -i        Input file containing a list of single sample vcf files, one per line
*   -n        Name for file
*   -r        Reference sequence
*   -b        Bed file to limit regions eg Named whole chromosomes
*********************************
"
}
while getopts "i:b:r:n:h" OPTION; do
	case $OPTION in
    	i)
        	if [ ! -e ${OPTARG} ]; then
                (echo "FAIL: gvcf file $OPTARG does not exist!" 1>&2)
                exit 1
            fi
            export gvcflist=${OPTARG}
            (printf "%-22s%s\n" "GVCF file" $OPTARG 1>&2)
            ;;
        n)
            export name=${OPTARG} 
            (printf "%-22s%s\n" "Name" $OPTARG 1>&2)
            ;;
        r)
        	if [ ! -e ${OPTARG} ]; then
                (echo "FAIL: Reference file $OPTARG does not exist!" 1>&2)
                exit 1
            fi
            export REFA=${OPTARG}
            (printf "%-22s%s\n" "Ref file" $OPTARG 1>&2)
            ;;
        b)
            if [ ! -e ${OPTARG} ]; then
                (echo "FAIL: Bed file $OPTARG does not exist!" 1>&2)
                exit 1
            fi
            export BEDFILE=${OPTARG}
            (printf "%-22s%s\n" "Bed file" $OPTARG 1>&2)
            ;;
        h)
            usage
            exit 0
            ;;
        *)
            (echo "FAILURE: $0 ${OPTION} ${OPTARG} is not valid!" 1>&2)
            usage
            exit 1
            ;;
    esac
done
	
