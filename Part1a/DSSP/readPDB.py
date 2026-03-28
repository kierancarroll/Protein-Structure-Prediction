#!/usr/bin/python

"""
Structural Bioinformatics Live coding test - Phi-psi angles

When you finish the assignment, the script should create an
output file containing the phi and psi angles and secondary
structure assignment of each residue. Please ONLY modify the
code in the three indicated blocks and do NOT use additional
python packages. Use spaces instead of tabs. Do not round
down in any calculation step. The commented #print() lines
can be used to test separate functions, but make sure that
all of them are commented when submtting to CodeGrade.

To run, make 'PDB' your working directory and use:

> python3 readPDB.py pdb_filename.pdb
"""

# Packages
from sys import argv
import os
from math import sqrt, atan2, degrees

# Vector functions that we need to calculate the angles
def dot_product(v1, v2):
    """ Calculate the dot product of two vectors """
    return v1[0]*v2[0]+v1[1]*v2[1]+v1[2]*v2[2]
#print(dot_product([1, 2, 3], [1, 3, 2]))

def cross_product(v1, v2):
    """ Calculate the cross product of two vectors """
    i = v1[1]*v2[2] - v1[2]*v2[1]
    j = v1[2]*v2[0] - v1[0]*v2[2]
    k = v1[0]*v2[1] - v1[1]*v2[0]
    return [i,j,k]
#print(cross_product([1, 2, 3], [1, 3, 2]))

def magnitude(v):
    """ Calculate the size of a vector """
    return sqrt(v[0]**2 + v[1]**2 + v[2]**2)
#print(magnitude([1, 2, 2]))

def minus(a,b):
    #assume same length for simplicity
    c= []
    for i in range(0,len(a)):
        c.append(a[i]-b[i])
    
    return c

# PDB file parser
def readPDB(PDB_file):
    """ Reads a PDB file and stores the atom
    coordinates and amino acid types of the protein """
    # open the file
    f = open(PDB_file, 'r')

    # dictionaries to store the output
    # pdb atom coordinates:
    #     pdbcoord[chain][residue_number][atom_type] = coordinates
    pdbcoord = {}
    # residue type per chain and residue number (i.e. store the sequence)
    #     pdbseq[chain][resnum] = restype
    pdbseq = {}

    # parse each line in the file
    for line in f:
        # remove whitespace at the end of the line
        line = line.strip()
        # only parse the lines containing atom coordinates
        if line[:4] == 'ATOM':
            # ATOM type (e.g. C-alpha)
            atom_type = line[12:16].strip()
            # AMINO ACID type (e.g. alanine)
            aa_type = line[17:20].strip()
            # residue number
            res_num = int(line[22:26])

            # Protein chain
            chain = line[21]
            # coordinates
            xcoord = float(line[30:38])
            ycoord = float(line[38:46])
            zcoord = float(line[46:54])

            # if chain does not exists create new entry
            if not chain in pdbcoord:
                pdbcoord[chain] = {}
                pdbseq[chain] = {}
            # if resnum does not exists create new entry
            if not res_num in pdbcoord[chain]:
                pdbcoord[chain][res_num] = {}

            # store coordinates as a vector
            pdbcoord[chain][res_num][atom_type] = [xcoord,ycoord,zcoord]
            # store sequence
            pdbseq[chain][res_num] = aa_type

    # close file
    f.close()

    # return dictionaries
    return pdbcoord, pdbseq
#print(readPDB('Data\\1TIM.pdb'))

### THE FOLLOWING THREE FUNCTIONS ARE THE ONES YOU NEED
### TO EDIT FOR THE ASSIGNMENT. ONLY EDIT THE INDICATED
### BLOCKS
def calculateDihedral(a1, a2, a3, a4):
    """ Calculates the normal vector of the planes
    defined by four atom coordinates """

    ### START CODING HERE
    # calculate normal vectors to the planes defined by a1,a2,a3 and a2,a3,a4
    # you may use the functions "cross_product","dot_product" and "magnitude" defined above
    # you can also use the python math function "atan2" and "degrees"

    # calculate connecting vectors (bonds)

    b21 = minus(a2, a1)
    b32 = minus(a3, a2) 
    b43 = minus(a4, a3)

    n1 = cross_product(b21, b32)
    n2 = cross_product(b32, b43)

    n1n2_dot = dot_product(n1, n2)
    n1n2_cross = cross_product(n1, n2)
    mag_n1n2_cross = magnitude(n1n2_cross)
    mag_n1 = magnitude(n1)
    mag_n2 = magnitude(n2)

    cos_theta = n1n2_dot / (mag_n1*mag_n2)
    sin_theta = mag_n1n2_cross / (mag_n1*mag_n2)

    theta = degrees(atan2(sin_theta, cos_theta))

    if dot_product(n1, b43) < 0:
        theta = -theta
    
    dihedral = theta # replace this line with your code
    ### END CODING HERE
    return dihedral
# print(calculateDihedral([1, 9, 2], [3, 2, 1], [2, 4, 7], [8, 2, 5]))

def assign_ss(phi, psi):
    """ Assign a secondary structure type based on the phi
    and psi angles of a residue """
    ### START CODING HERE
    # for code checking purposes use the terms "loop", "alpha" or "beta"
    secondary_structure = ""
    # if -100<= psi<= -90 and -120<=phi<=0 : 
    #     secondary_structure = "alpha"
    # if -90<= psi<= -80 and -130<=phi<=0 : 
    #     secondary_structure = "alpha"
    # if -80<= psi<= 70 and -140<=phi<=0 : 
    #     secondary_structure = "alpha"
    # if -70<= psi<= -60 and -150<=phi<=0 : 
    #     secondary_structure = "alpha"
    # if -60<= psi<= -50 and -155<=phi<=-8 : 
    #     secondary_structure = "alpha"
    # if -45<= psi<= -30 and -159<=phi<=-16 : 
    #     secondary_structure = "alpha"
    # if -30<= psi<= -15 and -163<=phi<=-24 : 
    #     secondary_structure = "alpha"
    # if -15 <= psi<= 0 and -167<=phi<=-32 : 
    #     secondary_structure = "alpha"
    # if 0<= psi<= 15 and -171<=phi<=-40 : 
    #     secondary_structure = "alpha"
    # if 15 <= psi<= 30 and -175<=phi<=-50 : 
    #     secondary_structure = "alpha"
    # if 30 <= psi<= 40 and -160<=phi<=-50 : 
    #     secondary_structure = "alpha"
    # if 40 <= psi<= 50 and -145<=phi<=-50 : 
    #     secondary_structure = "alpha"

    # if 50 < psi<= 60 and -157<=phi<=-50 : 
    #     secondary_structure = "beta"
    # if 60 <= psi<= 70 and -168<=phi<=-50 : 
    #     secondary_structure = "beta"
    # if 70 <= psi<= 80 and -180<=phi<=-50 : 
    #     secondary_structure = "beta"
    # if 80 <= psi<= 90 and -180<=phi<=-35 : 
    #     secondary_structure = "beta"
    # if 90 <= psi<= 100 and -180<=phi<=-20 : 
    #     secondary_structure = "beta"
    # if 100 <= psi<= 125 and -180<=phi<=-15 : 
    #     secondary_structure = "beta"
    # if 125 <= psi<= 150 and -180<=phi<=-10 : 
    #     secondary_structure = "beta"
    # if 150 <= psi<= 165 and -180<=phi<=-25 : 
    #     secondary_structure = "beta"
    # if 165 <= psi<= 180 and -180<=phi<=-40 : 
    #     secondary_structure = "beta"
    # if 90 <= psi<= 180 and 155<=phi<=180 : 
    #     secondary_structure = "beta"  
    # if -180 <= psi<= 160 and -180<=phi<=-50 : 
    #     secondary_structure = "beta"  

    # if -10 <= psi<= 0 and 60<=phi<=100 : 
    #     secondary_structure = "loop"
    # if 0 <= psi<= 10 and 50<=phi<=96 : 
    #     secondary_structure = "loop"
    # if 10 <= psi<= 20 and 40<=phi<=93 : 
    #     secondary_structure = "loop"
    # if 20 <= psi<= 30 and 30<=phi<=90 : 
    #     secondary_structure = "loop"
    # if 30 <= psi<= 45 and 28<=phi<=85 : 
    #     secondary_structure = "loop"
    # if 45 <= psi<= 60 and 25<=phi<=80 : 
    #     secondary_structure = "loop"
    # if 60 <= psi<= 75 and 22<=phi<=75 : 
    #     secondary_structure = "loop"
    # if 75 <= psi<= 90 and 20<=phi<=70 : 
    #     secondary_structure = "loop"    

    #TA's said map is too detailed, so I have to make it simpeler.
    if -175<= phi<=0 and -100<=psi<=50:
        secondary_structure = "alpha"
    if (-180<=phi<=0 or phi>170) and (50<= psi or psi<-160):
        secondary_structure = "beta"
    if 50<=phi<=90 and -10<=psi<=90:
        secondary_structure = "loop"
    if phi>0 and psi<0:
        secondary_structure = ""


        #what to return when no ss?
        #what to use as boundary cutoffs?

    ### END CODING HERE
    return secondary_structure
#print(assign_ss(60, 25))

def print_phi_psi(pdbcoord, pdbseq, outfile):
    """ given the PDB coordinates, calculate the dihedral
    angles of all the residues, assign secondary structure
    types and write them into an output file """
    f = open(outfile, 'w')

    # get the chains from the PDB file
    list_chains = sorted(pdbcoord.keys())

    for chain in list_chains:
        # get the sorted residue numbers from the pdbcoord dictionary
        list_residue_numbers = sorted(pdbcoord[chain].keys())
        print(list_residue_numbers)
        for res_num in list_residue_numbers:
            #print(res_num)
            # if certain residues are missing in the PDB file, you will
            # get a KeyError. Make sure your program does not crash, but
            # gives a warning when this happens
            try:
                ### START CODING HERE
                # phi, psi, ss = 0, 0, "test" # replace this line with your code
                if res_num == 1:
                    phi = 360
                    psi = psi = calculateDihedral(pdbcoord[chain][res_num]["N"],
                        pdbcoord[chain][res_num]["CA"],
                        pdbcoord[chain][res_num]["C"],
                        pdbcoord[chain][res_num+1]["N"])
                    ss = assign_ss(phi, psi)
                elif res_num == max(list_residue_numbers):
                    psi = 0
                    phi = calculateDihedral(pdbcoord[chain][res_num-1]["C"],
                        pdbcoord[chain][res_num]["N"],
                        pdbcoord[chain][res_num]["CA"],
                        pdbcoord[chain][res_num]["C"])
                    ss = assign_ss(phi, psi)
                elif res_num-1 not in list_residue_numbers:
                    if chain == "B" and res_num == 142:
                        print("YESSSSS")
                        print(pdbcoord[chain][res_num])
                        print(pdbcoord[chain][res_num]["N"])
                        print(pdbcoord[chain][res_num]["CA"])
                        print(pdbcoord[chain][res_num]["C"])
                        print(pdbcoord[chain][res_num+1]["N"])
                    
                    phi = 360
                    psi = calculateDihedral(pdbcoord[chain][res_num]["N"],
                        pdbcoord[chain][res_num]["CA"],
                        pdbcoord[chain][res_num]["C"],
                        pdbcoord[chain][res_num+1]["N"])
                    ss = assign_ss(phi, psi)
                elif res_num+1 not in list_residue_numbers:
                    psi = 0
                    phi = calculateDihedral(pdbcoord[chain][res_num-1]["C"],
                        pdbcoord[chain][res_num]["N"],
                        pdbcoord[chain][res_num]["CA"],
                        pdbcoord[chain][res_num]["C"])
                    ss = assign_ss(phi, psi)

                else: 
                    phi = calculateDihedral(pdbcoord[chain][res_num-1]["C"],
                        pdbcoord[chain][res_num]["N"],
                        pdbcoord[chain][res_num]["CA"],
                        pdbcoord[chain][res_num]["C"])
                    psi = calculateDihedral(pdbcoord[chain][res_num]["N"],
                        pdbcoord[chain][res_num]["CA"],
                        pdbcoord[chain][res_num]["C"],
                        pdbcoord[chain][res_num+1]["N"])
                    ss = assign_ss(phi, psi)
                ### END CODING HERE

            except KeyError:
                print('WARNING: KeyError:', KeyError, 'in residue', chain, res_num)

            # get amino acid
            aa_type = pdbseq[chain][res_num]
            # write into output file
            # print(phi)
            # print(f"ss is {ss}")
            print(chain, res_num, aa_type, phi, psi, ss, file=f)
    f.close()
    print('written:', outfile)

def main():
    # input PDB file
    f_in = argv[1]
    f_out = 'Output/phi_psi.txt'
    # read PDB file
    pdbcoord, pdbseq = readPDB(f_in)
    print_phi_psi(pdbcoord, pdbseq, f_out)
    # for testing
    # for i in ['1TIM', '3PG8']:
    #     f_in = 'student/{}.pdb'.format(i)
    #     print(f_in)
    #     f_out = 'student/output/phi_psi_{}.txt'.format(i)
    #
    #     # read PDB file
    #     pdbcoord, pdbseq = readPDB(f_in)
    #     print_phi_psi(pdbcoord, pdbseq, f_out)

if __name__ == '__main__':
    main()
