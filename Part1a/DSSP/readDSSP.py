#!/usr/bin/python

"""
Structural Bioinformatics assignment 1 - Phi-psi angles

When you finish the assignment, the script should create an
output file containing the amino acid propensities to be buried
in the protein core.

To run, make 'DSSP' your working directory and use:

> python3 readDSSP.py Data/
"""

# Packages
from sys import argv
import os


def read_AccUnfold():
    """ Read file with maximal possible surface accessibility
    per residue. Returns the values in a dictionary """
    # open file
    f = open('Data/AccUnfold.data', 'r')
    
    # create dictionary
    unfolded_acc = {}
    for line in f:
        splitline = line.strip().split()
        # unfolded_acc[amino_acid] = area
        unfolded_acc[splitline[0]] = float(splitline[2])
    f.close()
    return unfolded_acc

def read_dir(d, unfolded_acc):
    """ For each DSSP file in the input directory, extract the
    total number of each amino acid type and the number of buried
    amino acids per amino acid type
    """
    # initialize dictionaries
    # count all amino acids
    #   all_aa_count[aa] = count
    all_aa_count = {}
    # count buried amino acids
    #   buried_aa_count = count
    buried_aa_count = {}

    # parse all DSSP files in the directory
    for filename in [fn for fn in os.listdir(d) if fn.endswith('.dssp')]:
        # print(f"DSSP file = {filename}")
        f = open(os.path.join(d, filename), 'r')
        
        # start reading at the first line starting with '  # '
        start_reading = False
        for line in f:
            if line.startswith('  # '):
                start_reading = True
            elif start_reading:
                line = line.rstrip()

                # amino acid type
                aa_type = line[13]

                # skip amino acids marked '!'
                if aa_type == '!':
                    continue

                if aa_type.islower():
                    # print(aa_type)
                    
                # write conditional statements indicating what
                # needs to happen with 'special' residues
                    aa_type = 'C'

                if aa_type == 'X':
                    # print("FOUND AN X!!!!")
                    continue

                if aa_type == 'Z':
                    # print("FOUND AN Z!!!!")
                    continue

                # skip unknown amino acids


                # residue number
                res_num = int(line[5:10])
                # chain ID
                chain = line[11]
                # accessible surface area
                acc = float(line[34:38])

                # if the amino acid type is in the dictionaries,
                # add 1 to the total count, else create a new
                # entry in both dictionaries
                if aa_type in all_aa_count:
                    all_aa_count[aa_type] += 1
                else:
                    all_aa_count[aa_type] = 1
                    buried_aa_count[aa_type] = 0

                # check if the amino acid is buried
                buried = decide_if_buried(aa_type, acc, unfolded_acc)
                if buried:
                    buried_aa_count[aa_type] += 1

        # close file
        f.close()
    # return dictionaries
    return all_aa_count, buried_aa_count
#print(read_dir('Data\\DSSP_files_small_lib'))

def decide_if_buried(aa, acc, unfolded_acc):
    """ Calculate the fraction of buried surface area. If this
    fraction is less than seven percent, the amino acid is
    considered buried """

    buried = False
    # normal amino acids
    fraction_accessible_surface_area = acc / unfolded_acc[aa]
    if fraction_accessible_surface_area < 0.07:
        buried = True
    return buried

def print_propensities(all_aa_count, buried_aa_count, outfile):
    """ For each amino acid, calculate the propensity to be
    buried and write it into an output file """
    f = open(outfile, 'w')
    list_aa = sorted(all_aa_count.keys())


    total_aa_count = sum(all_aa_count.values())
    total_buried_count = sum(buried_aa_count.values())
    p_buried = total_buried_count/total_aa_count

    for aa in list_aa:
        count_aa = all_aa_count[aa]
        buried_aa = buried_aa_count[aa]
        p_buried_aa = buried_aa/count_aa

        propensity_buried = p_buried_aa/p_buried
        print(aa, propensity_buried, file = f)


def main():
    # check input directory
    d_in = argv[1]
    if not os.path.isdir(d_in):
        print(d_in, 'is not a directory')
        exit(1)
    outfile = 'Output/propensity_buried.txt'
    unfolded_acc = read_AccUnfold()
    all_aa_count, buried_aa_count = read_dir(d_in, unfolded_acc)
    print_propensities(all_aa_count, buried_aa_count, outfile)

if __name__ == '__main__':
    main()
