# -*- coding: utf-8 -*-
from os import listdir
import os,sys,tempfile
from os.path import isfile, join
from .Common.PDBUtils import PDBchain
import pickle
import numpy as np

local_path = os.path.dirname(os.path.realpath(__file__))

##################################################################################
#FUNCTION to REMOVE INSERTION CODES from NUMBERING
#
def stripInsertionCode(res):
        insertion = ""
        icode = ['Z','X','C','V','B','N','M','L','K','J','H','G','F','D','S','A','W','Q','E','R','T','Y','U','I','O','P'] #eg. 100A -> 100, 100B -> 100...
        for q in icode:
            if res.endswith(q):        #if last letter is non-numical
                #print res
                res,insertion = res[0:(len(res)-1)],q    #strip it
                #print res,insertion
        return res,insertion

##################################################################################
#FUNCTION to CHECK if a RESIDUE is a CDR RESIDUE (+/- 2) in Chothia/IMGT

def is_CDR(res,deff):
      
        _res,ins = stripInsertionCode(res)
        for CDR in definitions[deff]:
                if _res in definitions[deff][CDR]:
                        return CDR
        return False

##################################################################################
#FUNCTION to CHECK if a RESIDUE is a SPECIFIC CDR RESIDUE (+/-2) in Chothia/IMGT

def is_partic_CDR(res,deff,cdr_id):
        
        _res,ins = stripInsertionCode(res)
        if _res in definitions[deff][str(cdr_id)]:
                return cdr_id
        return False

##################################################################################
#PREREQUISITES#

#Classifying residues by hydrophobicity
Naive_HH = {    
'ALA': 'B',
'ARG': 'C',
'ASN': 'U',
'ASP': 'C',
'CYS': 'S',
'GLU': 'C',
'GLN': 'U',
'GLY': 'S',
'HIS': 'C',
'ILE': 'H',
'LEU': 'H',
'LYS': 'C',
'MET': 'B',
'PHE': 'H',
'PRO': 'S',
'SER': 'U',
'THR': 'U',
'TRP': 'H',
'TYR': 'H',
'VAL': 'H'}

coloring = {'H':100,'C':25,'U':50,'S':75}

#Three letter:One letter translation table
AAtable = {
'ALA': 'A',
'ARG': 'R',
'ASN': 'N',
'ASP': 'D',
'CYS': 'C',
'GLU': 'E',
'GLN': 'Q',
'GLY': 'G',
'HIS': 'H',
'ILE': 'I',
'LEU': 'L',
'LYS': 'K',
'MET': 'M',
'PHE': 'F',
'PRO': 'P',
'SER': 'S',
'THR': 'T',
'TRP': 'W',
'TYR': 'Y',
'VAL': 'V'}

#CDR Definitions - Chothia/IMGT +2 on either side...

definitions = {                 
                "chothia" : {"L1" : ["L22","L23","L24", "L25", "L26", "L27", "L28", "L29", "L30", "L31", "L32", "L33", "L34","L35","L36"], 
                                        "L2" : ["L48","L49","L50", "L51", "L52", "L53", "L54", "L55", "L56","L57","L58"],
                                        "L3" : ["L87","L88","L89", "L90", "L91", "L92", "L93", "L94", "L95", "L96", "L97","L98","L99"], 
                                        "H1" : ["H24","H25","H26", "H27", "H28", "H29", "H30", "H31", "H32","H33","H34"], 
                                        "H2" : ["H50","H51","H52", "H53", "H54", "H55", "H56","H57","H58"] ,
                                        "H3" : ["H93","H94","H95", "H96", "H97", "H98", "H99", "H100", "H101", "H102","H103","H104"]},
                "imgt" : {"L1" : ["L25","L26","L27","L28","L29","L30","L31","L32","L33","L34","L35","L36","L37","L38","L39","L40"],
                                        "L2" : ["L54","L55","L56","L57","L58","L59","L60","L61","L62","L63","L64","L65","L66", "L67"],
                                        "L3" : ["L103","L104","L105","L106","L107","L108","L109","L110","L111","L112","L113","L114","L115","L116","L117","L118","L119"],
                                        "H1" : ["H25","H26","H27","H28","H29","H30","H31","H32","H33","H34","H35","H36","H37","H38","H39","H40"],
                                        "H2" : ["H54","H55","H56","H57","H58","H59","H60","H61","H62","H63","H64","H65","H66", "H67"],
                                        "H3" : ["H103","H104","H105","H106","H107","H108","H109","H110","H111","H112","H113","H114","H115","H116","H117","H118","H119"]
                        }
                }

##############################################################################################
#FETCHES  the TOTAL AREA of the SIDE-CHAIN

def parsePSAArea(psafile):

        dicto = dict()
        curr_chain = 'H'
        dicto['H'] = dict()
        dicto['L'] = dict()     #Initialise an empty dictionary, dicto = {'H':{},'L':{}}
        last = -1

        for line in open(psafile):
                        line =        line.strip()    #Creat a list, items of which were separated by \n
                        
                        if line[0:6] =='ACCESS':
                                sid_int = int(line[6:11])
                                if sid_int<last:
                                        curr_chain = 'L'
                                last = sid_int
                                sid = line[6:12].replace(" ","")
                                dicto[curr_chain][sid] = float(line[55:61])
                                
        return dicto

#############################################################################################
#PARSES the PSA OUTPUT, Chains should be HEAVY FIRST, then LIGHT.

def parsePSA(psafile, verbose=True):

        dicto = dict()
        curr_chain = 'H'
        dicto['H'] = dict()
        dicto['L'] = dict()     #Initialise an empty dictionary, dicto = {'H':{},'L':{}}
        last = -1
        
        for line in open(psafile):
                        line =        line.strip()    #Create a list, items of which were separated by \n
                        if verbose:
                            print(line)
                        if line[0:6] =='ACCESS':
                                sid_int = int(line[6:11])
                                if sid_int<last:
                                        curr_chain = 'L'
                                last = sid_int
                                sid = line[6:12].replace(" ","")
                                dicto[curr_chain][sid] = float(line[61:67])     #This code populates the dictionary with the appropriate info...
        return dicto

#############################################################################################
#STARTS the PSA SOFTWARE - VERSION DEPENDS ON OS

def runPSA(pdb_file,where_to,verbose=True):
        
        extension = ""

        #If we are on a mac, run the mac version.
        if (sys.platform=='darwin'):
                extension = "_mac"
        os.system("psa"+extension+" -t "+pdb_file+" > "+where_to)      #the bash code to run PSA

#############################################################################################
#CREATES a TEMPORARY FOLDER in the USER DIRECTORY. Returns as a variable#
def create_temp_folder():
        dirpath = tempfile.mkdtemp()
        return dirpath

#############################################################################################
#NORMALISES HYDROPHOBICITY to a Z-SCORE#

def normalize(matrix,index):

        vals = []

        for residue in matrix:
                vals.append(matrix[residue][index]) #adds the appropriate hydrophobicity value H(R,S), unnormalised hydrophobicity R in scoring scheme S
        
        annotation = dict()
        
        mu = np.mean(vals)      #compute mean of the list
        sigma = np.std(vals)    #compute sd of the list
        
        for residue in matrix:

                #Normalizing to between 1 and 2
                annotation[residue]= ((matrix[residue][index]+(0-min(vals)))/((max(vals)-min(vals))))+1.0
        
        return annotation

############################################################################################
#FUNCTION to EVALUATE CHARGE of RESIDUES#


#######################################################################################
#MORE PREREQUISITES

#Which of the three classes do we belong to: positive, negative, or hydrophobic (or none)?
residue_classes = ['hydrophobic','positive','negative']

#######################################################################################
#PRIMARY ANNOTATING FUNCTION#

def CreateAnnotation(annotation_index,which_ph,input_file,output_file,chains,numbering_scheme,output_path,verbose=True):
        
        #Load In All Hydrophobicity Information from hydrophobics.txt

        hydrophobics = dict()
        
        for line in open(join(local_path, 'dat', 'Hydrophobics.txt')):
                line = line.strip().split('\t')
                hydrophobics[line[0].upper()] = (float(line[1]),float(line[2]),float(line[3]),float(line[4]),float(line[5]))    #key = ALA,ILE etc. value = tuple with 5 separate scores
        
        #Normalize the hydrophobics

        hydrophobicity_annotation = normalize(hydrophobics,annotation_index)    #calls up a function to normalise the scores within requested scoring system
        
        #Set up a temporary directory

        temp_dir = create_temp_folder()
        
        os.mkdir(join(temp_dir,'surface'))      #Creates a temporary directory called surface

        if verbose:
            print("Temporary results stored in", temp_dir)

        chothia_file = join(temp_dir,'input.pdb')

        os.system('cp '+input_file+' '+chothia_file)    #note variable is called chothia_file, but may be numbered in imgt

        
        #STEP 1. Get the surface-exposed residues by running PSA

        surface_file = join(temp_dir,'surface','result.psa')    #generate a new temporary file in temp directory 'surface'

        runPSA(chothia_file,surface_file)  #Starts up the PSA software, depending on your current OS

        asa = parsePSA(surface_file, verbose=verbose)    #Returns a dictionary with PSA values for each H or L chain
        
        asa_area = parsePSAArea(surface_file)   #Returns a dictionary with total areas for each side chain within each H or L chain
        

        #STEP 2: Evaluate Hydrophobicity-Scaled Accessible Surface Areas (HASAs) and Charges
        
        ab_structure = {'H':PDBchain(chothia_file,'H'),'L':PDBchain(chothia_file,'L')}  #Load in the ab heavy and light chains in following format
        heavy_fv_charge = 0
        light_fv_charge = 0
        h1_charge = 0
        h2_charge = 0
        h3_charge = 0
        l1_charge = 0
        l2_charge = 0
        l3_charge = 0

        num_cdr_charged = 0
        num_heavy_fv_charged = 0
        num_light_fv_charged = 0

        residues = dict()
        
        pairwise_PPC_contrib = {}
        pairwise_PNC_contrib = {}
        pairwise_PSH_contrib = {}
        distances_dict = {}

        for chain in ['H','L']:
                for elem in sorted(ab_structure[chain].residues):
                        
                        typ = ab_structure[chain].residues[elem].res_type   #Assign the residue a type

                        r_elem = {'res':ab_structure[chain].residues[elem],'typ':typ,'charge':0}   #store this type, add future properties
                        bfact = 0
                        res_asa = 0
                        res_asa_area = 0

                        try:
                                res_asa = asa[chain][str(elem[0])+elem[1]]      #Looks up in the returned dictionaries from PSA software for asa['H']['4H'], for example
                                res_asa_area = asa_area[chain][str(elem[0])+elem[1]]    #Looks up as above, but in the area dictionary
                        
                        except KeyError:
                                #IN PROGRESS: Sometimes ASA skips residues -- especially the terminal ones.
                                sys.stderr.write("ASA ERROR: %s" % input_file)  #Write these messages to standard error for diagnosis
                                #sys.stderr.write(" Method: %d\n" % annotation)  #Write these messages to standard error for diagnosis
                                #quit()
                                
                        if res_asa < 7.5:       #If residue is buried (accessible surface area of less than 7.5, ignore.
                                continue

                        r_elem['asa'] = res_asa             #Populates residue dictionary with asa score
                        r_elem['asa_sum'] = res_asa_area    #Populates residue diction with asa area score
                        if np.isnan(r_elem['asa_sum']) == True:
                            if verbose: print("NAN Residue Detected: "+r_elem['typ'],chain,elem[0]+elem[1])
                            break
                        r_elem['hydrophobic'] = float(hydrophobicity_annotation[typ]) #Looks up normalised hydrophobicity score for this residue, populates residue dictionary.        
                
                        
                        residues[(chain,elem)] = r_elem     #Finally collates all residues in the ab together, key is chain and number and value is their property dictionary
                

                #Define CDR neighborhood- so as not to calculate CDRs only...
                cdr_vicinity = []

                #Salt Bridge List, for second iteration...
                sb_list = []
                num_saltbridges = 0

                #Calculate cdrs and their neighbors.
                number_cdr_residues = 0
                number_heavy_fv_residues = 0
                number_light_fv_residues = 0        
        
                for r1 in residues:
                        numbering = r1[0]+str(r1[1][0])          #residues dictionary has tuple keys: (chain,elem); so eg. H111, no insertion code
                        #print "**********"+str(residues[r1]['typ'])+"-"+str(r1[0])+str(r1[1][0])+"**********"
                        if is_CDR(numbering,numbering_scheme)==False:
                                if r1[0] == "H":
                                        #print AAtable[str(residues[r1]['typ'])]
                                        if AAtable[str(residues[r1]['typ'])] == "D" or AAtable[str(residues[r1]['typ'])] == "E":
                                                heavy_fv_charge = heavy_fv_charge - 1
                                                num_heavy_fv_charged += 1
                                                residues[r1]['negative'] = -1
                                                residues[r1]['charge'] = -1
                                        elif AAtable[str(residues[r1]['typ'])] == "R" or AAtable[str(residues[r1]['typ'])] == "K":
                                                heavy_fv_charge = heavy_fv_charge + 1
                                                num_heavy_fv_charged += 1
                                                residues[r1]['positive'] = 1
                                                residues[r1]['charge'] = 1
                                        elif AAtable[str(residues[r1]['typ'])] == "H":
                                                heavy_fv_charge = heavy_fv_charge + 0.1        #appropriate at pH 7.4 according to Henderson-Hasselbalch. Could generalise method to any given pH.
                                                num_heavy_fv_charged += 1
                                                residues[r1]['positive'] = 0.1
                                                residues[r1]['charge'] = 0.1
                                
                                        number_heavy_fv_residues += 1

                                        if verbose:
                                            print(str(r1),str(residues[r1]['typ']),"Heavy Fv Charge is: ",heavy_fv_charge)

                                        continue

                                elif r1[0] == "L":
                                        if AAtable[str(residues[r1]['typ'])] == "D" or AAtable[str(residues[r1]['typ'])] == "E":
                                                light_fv_charge = light_fv_charge - 1
                                                num_light_fv_charged += 1
                                                residues[r1]['negative'] = -1
                                                residues[r1]['charge'] = -1
                                        elif AAtable[str(residues[r1]['typ'])] == "R" or AAtable[str(residues[r1]['typ'])] == "K":
                                                light_fv_charge = light_fv_charge + 1
                                                num_light_fv_charged += 1
                                                residues[r1]['positive'] = 1
                                                residues[r1]['charge'] = 1
                                        elif AAtable[str(residues[r1]['typ'])] == "H":
                                                light_fv_charge = light_fv_charge + 0.1        
                                                num_light_fv_charged += 1
                                                residues[r1]['positive'] = 0.1
                                                residues[r1]['charge'] = 0.1

                                        number_light_fv_residues += 1
                                        
                                        if verbose:
                                            print(str(r1),str(residues[r1]['typ']),"Light Fv Charge is: ",light_fv_charge)

                                        continue

                        else:
                                #print AAtable[str(residues[r1]['typ'])]
                                if r1[0] == "L":
                                        if is_partic_CDR(numbering,numbering_scheme,"L1")=="L1":
                                                if AAtable[str(residues[r1]['typ'])] == "D" or AAtable[str(residues[r1]['typ'])] == "E":
                                                        l1_charge = l1_charge - 1
                                                        num_cdr_charged += 1
                                                        residues[r1]['negative'] = -1
                                                        residues[r1]['charge'] = -1
                                                elif AAtable[str(residues[r1]['typ'])] == "R" or AAtable[str(residues[r1]['typ'])] == "K":
                                                        l1_charge = l1_charge + 1
                                                        num_cdr_charged += 1
                                                        residues[r1]['positive'] = 1
                                                        residues[r1]['charge'] = 1
                                                elif AAtable[str(residues[r1]['typ'])] == "H":
                                                        l1_charge = l1_charge + 0.1        #appropriate at pH 7.4 according to Henderson-Hasselbalch. Could generalise method to any given pH by evaluating this equation.
                                                        residues[r1]['positive'] = 0.1
                                                        residues[r1]['charge'] = 0.1
                                                        num_cdr_charged += 1


                                        if is_partic_CDR(numbering,numbering_scheme,"L2")=="L2":
                                                if AAtable[str(residues[r1]['typ'])] == "D" or AAtable[str(residues[r1]['typ'])] == "E":
                                                        l2_charge = l2_charge - 1
                                                        num_cdr_charged += 1
                                                        residues[r1]['negative'] = -1
                                                        residues[r1]['charge'] = -1
                                                elif AAtable[str(residues[r1]['typ'])] == "R" or AAtable[str(residues[r1]['typ'])] == "K":
                                                        l2_charge = l2_charge + 1
                                                        num_cdr_charged += 1
                                                        residues[r1]['positive'] = 1
                                                        residues[r1]['charge'] = 1
                                                elif AAtable[str(residues[r1]['typ'])] == "H":
                                                        l2_charge = l2_charge + 0.1        #appropriate at pH 7.4 according to Henderson-Hasselbalch. Could generalise method to any given pH by evaluating this equation.
                                                        residues[r1]['positive'] = 0.1
                                                        residues[r1]['charge'] = 0.1
                                                        num_cdr_charged += 1

                                        if is_partic_CDR(numbering,numbering_scheme,"L3")=="L3":
                                                if AAtable[str(residues[r1]['typ'])] == "D" or AAtable[str(residues[r1]['typ'])] == "E":
                                                        l3_charge = l3_charge - 1
                                                        num_cdr_charged += 1
                                                        residues[r1]['negative'] = -1
                                                        residues[r1]['charge'] = -1
                                                elif AAtable[str(residues[r1]['typ'])] == "R" or AAtable[str(residues[r1]['typ'])] == "K":
                                                        l3_charge = l3_charge + 1
                                                        num_cdr_charged += 1
                                                        residues[r1]['positive'] = 1
                                                        residues[r1]['charge'] = 1
                                                elif AAtable[str(residues[r1]['typ'])] == "H":
                                                        l3_charge = l3_charge + 0.1        #appropriate at pH 7.4 according to Henderson-Hasselbalch. Could generalise method to any given pH by evaluating this equation.
                                                        residues[r1]['positive'] = 0.1
                                                        residues[r1]['charge'] = 0.1
                                                        num_cdr_charged += 1


                                        if AAtable[str(residues[r1]['typ'])] == "D" or AAtable[str(residues[r1]['typ'])] == "E":
                                                light_fv_charge = light_fv_charge - 1
                                                num_light_fv_charged += 1
                                                residues[r1]['negative'] = -1
                                                residues[r1]['charge'] = -1
                                        elif AAtable[str(residues[r1]['typ'])] == "R" or AAtable[str(residues[r1]['typ'])] == "K":
                                                light_fv_charge = light_fv_charge + 1
                                                num_light_fv_charged += 1
                                                residues[r1]['positive'] = 1
                                                residues[r1]['charge'] = 1
                                        elif AAtable[str(residues[r1]['typ'])] == "H":
                                                light_fv_charge = light_fv_charge + 0.1        
                                                num_light_fv_charged += 1
                                                residues[r1]['positive'] = 0.1
                                                residues[r1]['charge'] = 0.1
                                        number_light_fv_residues += 1

                                        if verbose:
                                            print(str(r1),str(residues[r1]['typ']),"Light Fv Charge is: ",light_fv_charge)


                                elif r1[0] == "H":
                                        if is_partic_CDR(numbering,numbering_scheme,"H1")=="H1":
                                                if AAtable[str(residues[r1]['typ'])] == "D" or AAtable[str(residues[r1]['typ'])] == "E":
                                                        h1_charge = h1_charge - 1
                                                        num_cdr_charged += 1
                                                        residues[r1]['negative'] = -1
                                                        residues[r1]['charge'] = -1
                                                elif AAtable[str(residues[r1]['typ'])] == "R" or AAtable[str(residues[r1]['typ'])] == "K":
                                                        h1_charge = h1_charge + 1
                                                        num_cdr_charged += 1
                                                        residues[r1]['positive'] = 1
                                                        residues[r1]['charge'] = 1
                                                elif AAtable[str(residues[r1]['typ'])] == "H":
                                                        h1_charge = h1_charge + 0.1        #appropriate at pH 7.4 according to Henderson-Hasselbalch. Could generalise method to any given pH by evaluating this equation.
                                                        num_cdr_charged += 1
                                                        residues[r1]['positive'] = 0.1
                                                        residues[r1]['charge'] = 0.1

                                        if is_partic_CDR(numbering,numbering_scheme,"H2")=="H2":
                                                if AAtable[str(residues[r1]['typ'])] == "D" or AAtable[str(residues[r1]['typ'])] == "E":
                                                        h2_charge = h2_charge - 1
                                                        num_cdr_charged += 1
                                                        residues[r1]['negative'] = -1
                                                        residues[r1]['charge'] = -1
                                                elif AAtable[str(residues[r1]['typ'])] == "R" or AAtable[str(residues[r1]['typ'])] == "K":
                                                        h2_charge = h2_charge + 1
                                                        num_cdr_charged += 1
                                                        residues[r1]['positive'] = 1
                                                        residues[r1]['charge'] = 1
                                                elif AAtable[str(residues[r1]['typ'])] == "H":
                                                        h2_charge = h2_charge + 0.1        #appropriate at pH 7.4 according to Henderson-Hasselbalch. Could generalise method to any given pH by evaluating this equation.
                                                        num_cdr_charged += 1
                                                        residues[r1]['positive'] = 0.1
                                                        residues[r1]['charge'] = 0.1

                                        if is_partic_CDR(numbering,numbering_scheme,"H3")=="H3":
                                                if AAtable[str(residues[r1]['typ'])] == "D" or AAtable[str(residues[r1]['typ'])] == "E":
                                                        h3_charge = h3_charge - 1
                                                        num_cdr_charged += 1
                                                        residues[r1]['negative'] = -1
                                                        residues[r1]['charge'] = -1
                                                elif AAtable[str(residues[r1]['typ'])] == "R" or AAtable[str(residues[r1]['typ'])] == "K":
                                                        h3_charge = h3_charge + 1
                                                        num_cdr_charged += 1
                                                        residues[r1]['positive'] = 1
                                                        residues[r1]['charge'] = 1
                                                elif AAtable[str(residues[r1]['typ'])] == "H":
                                                        h3_charge = h3_charge + 0.1        #appropriate at pH 7.4 according to Henderson-Hasselbalch. Could generalise method to any given pH by evaluating this equation.
                                                        num_cdr_charged += 1
                                                        residues[r1]['positive'] = 0.1
                                                        residues[r1]['charge'] = 0.1

                                        if AAtable[str(residues[r1]['typ'])] == "D" or AAtable[str(residues[r1]['typ'])] == "E":
                                                heavy_fv_charge = heavy_fv_charge - 1
                                                num_heavy_fv_charged += 1
                                                residues[r1]['negative'] = -1
                                                residues[r1]['charge'] = -1
                                        elif AAtable[str(residues[r1]['typ'])] == "R" or AAtable[str(residues[r1]['typ'])] == "K":
                                                heavy_fv_charge = heavy_fv_charge + 1
                                                num_heavy_fv_charged += 1
                                                residues[r1]['positive'] = 1
                                                residues[r1]['charge'] = 1
                                        elif AAtable[str(residues[r1]['typ'])] == "H":
                                                heavy_fv_charge = heavy_fv_charge + 0.1        #appropriate at pH 7.4 according to Henderson-Hasselbalch. Could generalise method to any given pH.
                                                num_heavy_fv_charged += 1
                                                residues[r1]['positive'] = 0.1
                                                residues[r1]['charge'] = 0.1
                                        number_heavy_fv_residues += 1

                                        if verbose:
                                            print(str(r1),str(residues[r1]['typ']),"Heavy Fv Charge is: ",heavy_fv_charge)


                                number_cdr_residues += 1

                                if r1 not in cdr_vicinity:
                                        cdr_vicinity.append(r1)     #build up cdr vicinity list, populated with resiudes that comprise the CDR +/- 2
                                """
                                print "Net L1 Charge is: ",l1_charge
                                print "Net L2 Charge is: ",l2_charge
                                print "Net L3 Charge is: ",l3_charge
                                print "Net H1 Charge is: ",h1_charge
                                print "Net H2 Charge is: ",h2_charge
                                print "Net H3 Charge is: ",h3_charge
                                print "Net Heavy Fv Charge is: ",heavy_fv_charge
                                print "Net Light Fv Charge is: ",light_fv_charge
                                """
                        for r2 in residues:

                                #Skip if we are the same residue or if the other is a CDR as well!
                                if r1 == r2 or r2 in cdr_vicinity:
                                        continue
                        
                                #If we are here, we know r1 is CDR and r2 is not. So let's measure whether r2 is also in the neighborhood...
                                res1 = residues[r1]['res']
                                res2 = residues[r2]['res']
                                d = res2.distance(res1,res2)    #Works out the lowest pairwise distance between all atoms in both residues

                                if d < 4.0:       #Arbitrary cutoff distance, here 4.0A, to assign non-CDR residue as being in the "CDR neighbourhood".
                                        if r2 not in cdr_vicinity:
                                                cdr_vicinity.append(r2)     #Add this one if not already in the list!
                                                
                #print residues

                if number_light_fv_residues != 0:
                        if verbose:
                            print("\nWe have ",len(cdr_vicinity)," residues in the CDR vicinity of which ",number_cdr_residues,' are genuine CDR residues.')
                            print("A total of ",len(residues),' residues have been recorded.')
                        
                            #On this iteration, with both H and L in our residues dictionary, look for salt bridges and neutralise charge if we find they exist...
                            print("\nChecking for possible salt bridges using a distance cutoff of 3.2A between formally, oppositely charged residues.\n")
                        for r1 in residues:
                            for r2 in residues:
                                if r1 == r2:
                                    continue
                             
                                res1 = residues[r1]['res']
                                res2 = residues[r2]['res']
                            
                                donors = ["LYS","ARG"]      #not using histidine as only infrequently positively charged at pH 7.4
                                acceptors = ["ASP","GLU"]

                                if res1.res_type in donors:
                                    if res2.res_type in acceptors:
                                        d = res1.sb_distance(res1,res2)
                                        #print r1[0],r1[1][0],r1[1][1],r2[0],r2[1][0],r2[1][1]
                                        if d < 3.2:     #Literature recommended cutoff for salt bridge formation
                                            residues[r1]['Positive'] = 0
                                            residues[r1]['Charge'] = 0
                                            residues[r1]['hydrophobic'] = hydrophobicity_annotation["GLY"]
                                            residues[r2]['Negative'] = 0
                                            residues[r2]['Charge'] = 0      #Neutralise all charges - assume in permanent salt bridge so not physiologically relevant
                                            residues[r2]['hydrophobic'] = hydrophobicity_annotation["GLY"]
                                            sb_list.append((str(r1[0])+str(r1[1][0])+str(r1[1][1])+": "+str(res1.res_type),str(r2[0])+str(r2[1][0])+str(r2[1][1])+": "+str(res2.res_type),str("{0:.4f}".format(d))))
                                            num_saltbridges += 1

                #We will collect the following data: 
                #1. The number of CDR residues.
                #2. The number of residues in CDR vicinity.
                #3. The number of residues on the surface.
                #4. The surface area of the entire molecule [v]
                #5. The hydrophobicity-weighted surface area (HASA) of the entire molecule [v]
                #6. The Adjacency matrix of the entire molecule
                #7. Overall Fv Charge
                #8. Charge for each CDR
                #9. Fraction of Charged Residues in the Fv
                #10. Fraction of Charged Residues across CDRs
                
                # Calculate the TOTAL surface area (Total ASA)
                total_area = 0.0
                
                #Hydrophobicity-scaled surface area (Total HASA)
                h_asa_total = 0.0

                #Charge-scaled surface area (Total CASA)
                c_asa_total = 0.0

                #Charge-scaled surface area (Heavy Fv Only)
                c_asa_heavyfv_total = 0.0
            
                #Charge-scaled surface area (Light Fv Only)
                c_asa_lightfv_total = 0.0
    
                for r1 in residues:
                        total_area+=residues[r1]['asa_sum']
                        h_asa_total+=residues[r1]['asa_sum']*residues[r1]['hydrophobic'] #Directly multiply each residue's (all residues) asa by its hydrophobicity score (linear measure!)
                        c_asa_total+=residues[r1]['asa_sum']*residues[r1]['charge'] #Directly multiply each residue's (all residues) asa by its charge (linear measure!)
                        #print c_asa_total,r1,residues[r1]['typ']
                        if r1[0] == "H":
                            c_asa_heavyfv_total += residues[r1]['asa_sum']*residues[r1]['charge']
                        elif r1[0] == "L":
                            c_asa_lightfv_total += residues[r1]['asa_sum']*residues[r1]['charge']
                        
                #Calculate CDR-only surface area (CDR ASA)
                cdr_area = 0.0

                #Calcualte the CDR-only (CDR vicinity) hydrophobicity-scaled surface area (CDR HASA)
                h_asa_cdr = 0.0
                
                #Charge-scaled surface area(CDR CASA)
                c_asa_cdr = 0.0

                #Charge-scaled heavy CDR surface area (HCDR CASA)
                c_asa_hcdr = 0.0

                #Charge-scaled light CDR surface area (LCDR CASA)
                c_asa_lcdr = 0.0

                #Only look at the residues in the immediate vicinity of the CDRs
                for r1 in cdr_vicinity:
                        
                        cdr_area+=residues[r1]['asa_sum']
                        h_asa_cdr+=residues[r1]['asa_sum']*residues[r1]['hydrophobic']  #Directly multiply each residue's (CDR vicinity residues) asa by its hydrophobicity score (linear!)
                        c_asa_cdr+=residues[r1]['asa_sum']*residues[r1]['charge']   #Directly multiply each residue's (CDR vicinity residues) asa by its charge (linear!)
                        if r1[0] == "H":
                            c_asa_hcdr += residues[r1]['asa_sum']*residues[r1]['charge']
                        elif r1[0] == "L":
                            c_asa_lcdr += residues[r1]['asa_sum']*residues[r1]['charge']



                #####NEW CALCULATION OF NET CHARGE#####
                new_hfv_charge = 0
                new_lfv_charge = 0

                for r1 in residues:
                        if r1[0] == "H":
                            if residues[r1]['charge'] != 0:
                                if verbose:
                                    print(str(r1),residues[r1]['typ'],residues[r1]['charge'])
                                new_hfv_charge += residues[r1]['charge']
                        elif r1[0] == "L":
                            if residues[r1]['charge'] != 0:
                                if verbose:
                                    print(str(r1),residues[r1]['typ'],residues[r1]['charge'])
                                new_lfv_charge += residues[r1]['charge']


                if number_light_fv_residues != 0 and verbose:
                        print("\nSUMMARY HYDROPHOBICITY AND CHARGE RESULTS:\n")
                        
                        print("ABSOLUTE SURFACE AREA VALUES")
                        print("The Total Absolute Surface Area of your Fv is: ",total_area)
                        print("The CDR Vicinity Absolute Surface Area of your Fv is: ",cdr_area)

                        print("\nLINEARLY-WEIGHTED HYDROPHOBICITY AND CHARGE")
                        print("The Total LINEARLY Surface-weighted Hydrophobicity of your Fv is: ",h_asa_total)
                        print("The CDR LINEARLY Surface-weighted Hydrophobicity of your Fv is: ",h_asa_cdr)
                        print("The Total LINEARLY Surface-weighted Charge of your Fv is: ",c_asa_total)
                        print("The CDR LINEARLY Surface-weighted Charge of your Fv is: ",c_asa_cdr)
                        """
                        print "\nSEQUENCE-DETERMINED CHARGE PROPERTIES"
                        print "Net L1 Charge of your Fv is: ",l1_charge
                        print "Net L2 Charge of your Fv is: ",l2_charge
                        print "Net L3 Charge of your Fv is: ",l3_charge
                        print "Net H1 Charge of your Fv is: ",h1_charge
                        print "Net H2 Charge of your Fv is: ",h2_charge
                        print "Net H3 Charge of your Fv is: ",h3_charge
                        print "Net Heavy CDR Charge of your Fv is: ",str(float(sum([h1_charge,h2_charge,h3_charge])))
                        print "Net Light CDR Charge of your Fv is: ",str(float(sum([l1_charge,l2_charge,l3_charge])))
                        print "Net CDR Charge of your Fv is: ",str(float(sum([l1_charge,l2_charge,l3_charge,h1_charge,h2_charge,h3_charge])))
                        """
                        print("Net Heavy Fv Charge of your Fv is: ",new_hfv_charge)
                        print("Net Light Fv Charge of your Fv is: ",new_lfv_charge)
                        print("Number of Charged CDR Residues in your Fv is: "+str(num_cdr_charged)+"/"+str(number_cdr_residues))
                        print("Number of Charged Heavy Fv Residues in your Fv is: "+str(num_heavy_fv_charged)+"/"+str(number_heavy_fv_residues))
                        print("Number of Charged Light Fv Residues in your Fv is: "+str(num_light_fv_charged)+"/"+str(number_light_fv_residues))
                        print("Fraction of Charged CDR Residues in your Fv is: ",str(float(num_cdr_charged)/float(number_cdr_residues)))
                        print("Fraction of Charged Heavy Fv Residues in your Fv is: ",str(float(num_heavy_fv_charged)/float(number_heavy_fv_residues)))
                        print("Fraction of Charged Light Fv Residues in your Fv is: ",str(float(num_light_fv_charged)/float(number_light_fv_residues)))
                        print("Number of Salt Bridges in your Fv is: ", str(num_saltbridges))
                        print("Salt bridge components: " + str(sb_list))

                ###################################################################################################

                #ADJACENCY MATRIX FOR THE ENTIRE MOLECULE
                
                adj_matrix = dict()
                for i in residue_classes:       #Hydrophobic, Positively Charged, or Negatively Charged           
                        adj_matrix[i] = dict()
                        for j in residue_classes:
                                adj_matrix[i][j] = 0

                for r1 in residues:
                        for r2 in residues:
                                if r1 != r2:        #pairwise comparisons of residues (r1 must be different to r2)

                                        res1 = residues[r1]['res']
                                        res2 = residues[r2]['res']
                                        d = res2.distance(res1,res2)    #calculate the distance between each residue (COMs?)
                                
                                        #Adjacency matrix looks only at values within 7.5 A of each other.

                                        if d > 7.5:
                                                continue        #ignore pairwise combination if over 7.5A apart

                                        for c1 in residue_classes:        
                                                for c2 in residue_classes:
                                                    if c1==c2:      #Only interested in patches of the same type of interaction (eg. hydrophob, +ve charge or -ve charge)
                                                        if c1 in residues[r1] and c2 in residues[r2]:
                                                                #The Coulombic measure.
                                                                coulombic_score = (residues[r1][c1]*residues[r2][c2])/(d*d)
                                                                adj_matrix[c1][c2] += coulombic_score    #THIS IS THE TOTAL PATCH HYDROPHOBICITY SCORE!
                #ADJACENCY MATRIX FOR JUST THE CDRs
                
                adj_matrix_cdr = dict()
                for i in residue_classes:
                        adj_matrix_cdr[i] = dict()
                        for j in residue_classes:
                                adj_matrix_cdr[i][j] = 0

                for r1 in cdr_vicinity:
                        for r2 in cdr_vicinity:
                                if r1 != r2:        #As above, but just for residues in the CDR vicinity

                                        res1 = residues[r1]['res']
                                        res2 = residues[r2]['res']
                                        d = res2.distance(res1,res2)

                                        #Adjacency matrix looks only at values within 7.5 A from each other.
                                        
                                        if d > 7.5:
                                                continue        #ignore pairwise combination if >7.5A apart

                                        for c1 in residue_classes:        
                                                for c2 in residue_classes:
                                                    if c1 == c2:        #Only interested in patches of the same type of interaction (eg. hydrophob, +ve charge or -ve charge)
                                                        if c1 in residues[r1] and c2 in residues[r2]:
                                                                #The Coulombic measure.
                                                                coulombic_score = (residues[r1][c1]*residues[r2][c2])/(d*d)
                                                                adj_matrix_cdr[c1][c2] +=coulombic_score    #THIS IS THE CDR PATCH HYDROPHOBICITY SCORE!
                                                                
                                                                #if c1 and c2 == "positive":
                                                                    #pairwise_PPC_contrib.update({str(res1.res_type)+str(r1[0])+str(r1[1][0])+str(r1[1][1])+"-"+str(res2.res_type)+str(r2[0])+str(r2[1][0])+str(r2[1][1]):coulombic_score})
                                                                #if c1 and c2 == "negative":
                                                                    #pairwise_PNC_contrib.update({str(res1.res_type)+str(r1[0])+str(r1[1][0])+str(r1[1][1])+"-"+str(res2.res_type)+str(r2[0])+str(r2[1][0])+str(r2[1][1]):coulombic_score})
                                                                if c1 and c2 == "hydrophobic":
                                                                    pairwise_PSH_contrib.update({str(res1.res_type)+str(r1[0])+str(r1[1][0])+str(r1[1][1])+"-"+str(res2.res_type)+str(r2[0])+str(r2[1][0])+str(r2[1][1]):[coulombic_score,d]})
                                                                #if d < 1.25:
                                                                    #distances_dict.update({str(res1.res_type)+str(r1[0])+str(r1[1][0])+str(r1[1][1])+"-"+str(res2.res_type)+str(r2[0])+str(r2[1][0])+str(r2[1][1]):d})    


                #print("\nPPC: ",pairwise_PPC_contrib)
                #print("\nLength of PPC contrib: ",len(pairwise_PPC_contrib))
                #print("\nPNC: ",pairwise_PNC_contrib)
                #print("\nLength of PNC contrib: ",len(pairwise_PNC_contrib))
                print("\nPSH: ",pairwise_PSH_contrib)
                print("\nLength of PSH contrib: ",len(pairwise_PSH_contrib))

                
                import json

               
                if number_light_fv_residues != 0 and verbose:
                        print("\nPATCH-WEIGHTED HYDROPHOBICITY")
                        print("The Total PATCH Surface-weighted Hydrophobicity of your Fv is: ",adj_matrix['hydrophobic']['hydrophobic'])
                        print("The CDR PATCH Surface-weighted Hydrophobicity of your Fv is: ",adj_matrix_cdr['hydrophobic']['hydrophobic'])
                

                
                ##########################################################################################################

                #Full statistics used for calculations.                
                if number_light_fv_residues != 0:
                        if verbose:
                            print(cdr_vicinity)
                        stats = dict()
                        stats[annotation_index] = dict()
                        stats[annotation_index]['Patch_Hydrophob_CDR'] = float("{0:.4f}".format(adj_matrix_cdr['hydrophobic']['hydrophobic']))     #CDR Vicinity Patch HASA
                        stats[annotation_index]['Patch_Hydrophob_Total'] = float("{0:.4f}".format(adj_matrix['hydrophobic']['hydrophobic']))         #Total Patch HASA
                        stats[annotation_index]['Patch_Pos_Charge_CDR'] = float("{0:.4f}".format(adj_matrix_cdr['positive']['positive']))     #CDR Vicinity Patch +CASA
                        stats[annotation_index]['Patch_Pos_Charge_Total'] = float("{0:.4f}".format(adj_matrix['positive']['positive']))         #Total Patch +CASA
                        stats[annotation_index]['Patch_Neg_Charge_CDR'] = float("{0:.4f}".format(adj_matrix_cdr['negative']['negative']))     #CDR Vicinity Patch -CASA
                        stats[annotation_index]['Patch_Neg_Charge_Total'] = float("{0:.4f}".format(adj_matrix['negative']['negative']))         #Total Patch -CASA

                        stats[annotation_index]['Total_Accessible_Surface_Area'] = float("{0:.4f}".format(total_area))        #Total ASA
                        stats[annotation_index]['CDR_Vicinity_Accessible_Surface_Area'] = float("{0:.4f}".format(cdr_area))          #CDR Vicinity ASA
                        stats[annotation_index]['Linear_Hydrophob_Total'] = float("{0:.4f}".format(h_asa_total))       #Total Linear HASA
                        stats[annotation_index]['Linear_Hydrophob_CDR'] = float("{0:.4f}".format(h_asa_cdr))                #CDR Linear HASA
                        stats[annotation_index]['Linear_Charge_Total'] = float("{0:.4f}".format(c_asa_total))       #Total Linear CASA
                        stats[annotation_index]['Linear_Charge_CDR'] = float("{0:.4f}".format(c_asa_cdr))              #CDR Linear CASA
                        stats[annotation_index]['Linear_Charge_HCDR'] = float("{0:.4f}".format(c_asa_hcdr))             #HCDR Linear CASA
                        stats[annotation_index]['Linear_Charge_LCDR'] = float("{0:.4f}".format(c_asa_lcdr))             #LCDR Linear CASA
                        
                        stats[annotation_index]['Linear_Heavy_Fv_Charge'] = float("{0:.4f}".format(c_asa_heavyfv_total))
                        stats[annotation_index]['Linear_Light_Fv_Charge'] = float("{0:.4f}".format(c_asa_lightfv_total))

                        stats[annotation_index]['Number_Residues_Solvent_Exposed'] = len(residues)    #Number of solvent assessible residues
                        stats[annotation_index]['Number_CDR_Residues'] = number_cdr_residues   #Number of CDR residues
                        stats[annotation_index]['Number_CDR_Vicinity_Residues'] = len(cdr_vicinity) #Total number of residues in the CDR vicinity
                
                        stats[annotation_index]['Number_Heavy_Fv_Residues'] = number_heavy_fv_residues
                        stats[annotation_index]['Number_Light_Fv_Residues'] = number_light_fv_residues
                        stats[annotation_index]['Number of Predicted Salt Bridges'] = num_saltbridges
                        stats[annotation_index]['Salt Bridge Participants'] = sb_list

                        stats[annotation_index]['Proportion Charged CDR Residues'] = float("{0:.4f}".format(float(num_cdr_charged)/float(number_cdr_residues)))
                        stats[annotation_index]['Proportion Charged Heavy Fv Residues'] = float("{0:.4f}".format(float(num_heavy_fv_charged)/float(number_heavy_fv_residues)))
                        stats[annotation_index]['Proportion Charged Light Fv Residues'] = float("{0:.4f}".format(float(num_light_fv_charged)/float(number_light_fv_residues)))
                        """
                        stats[annotation_index]['Net H1 Charge'] = h1_charge
                        stats[annotation_index]['Net H2 Charge'] = h2_charge
                        stats[annotation_index]['Net H3 Charge'] = h3_charge
                        stats[annotation_index]['Net L1 Charge'] = l1_charge
                        stats[annotation_index]['Net L2 Charge'] = l2_charge
                        stats[annotation_index]['Net L3 Charge'] = l3_charge
                        stats[annotation_index]['Net Heavy CDR Charge'] = float("{0:.1f}".format(sum([h1_charge,h2_charge,h3_charge])))
                        stats[annotation_index]['Net Light CDR Charge'] = float("{0:.1f}".format(sum([l1_charge,l2_charge,l3_charge])))
                        stats[annotation_index]['Net Overall CDR Charge'] = float("{0:.1f}".format(sum([h1_charge,h2_charge,h3_charge,l1_charge,l2_charge,l3_charge])))
                        """
                        stats[annotation_index]['Net Heavy Fv Charge'] = float("{0:.1f}".format(new_hfv_charge))
                        stats[annotation_index]['Net Light Fv Charge'] = float("{0:.1f}".format(new_lfv_charge))
                        stats[annotation_index]['SFvCSP'] = float("{0:.2f}".format(new_hfv_charge*new_lfv_charge))

                        pickle.dump(stats,open(output_file,'wb'))    #Write the stats dictionary to a pickle file, non-binary format
                        print(output_file)
                        prefix = output_file.split('/')[-1][:-34]
                        print(prefix)
                        with open("/".join(output_file.split('/')[:-1])+"/"+prefix+"Hydrophobic_Contributions.json","w") as fo:
                            json.dump(pairwise_PSH_contrib,fo)
                        
                os.system('rm -rf '+temp_dir)   #Finally, forcibly remove all temporary files + folders

        #WRITE THE ANNOTATED PDB FILE!
        
        string_compat_cdrvic = []
        for q in cdr_vicinity:
            new_tup = (q[0],(str(q[1][0]),q[1][1]))
            string_compat_cdrvic.append(new_tup)

        gen_imgt_cdrs = ['27','28','29','30','31','32','33','34','35','36','37','38','56','57','58','59','60','61','62','63','64','65','105','106','107','108','109','110','111','112','113','114','115','116','117']

        if verbose:
            print(string_compat_cdrvic)
        
        with open(input_file,"r") as f:
            with open(input_file[:-4] + "_Annotated.pdb","w") as fo:
                for line in f.readlines():
                    if line[0:4] == "ATOM":
                        line = line.strip()
                        residue_id = str(line[23:27].replace(" ",""))
                        res,ins = stripInsertionCode(residue_id)
                        #print res,ins
                        res_tuple = (line[21],(res,ins))
                        #print res_tuple
                        #print string_compat_cdrvic
                        
                        if res in gen_imgt_cdrs:
                            fo.write("HETATM"+line[6:55])
                        else:
                            fo.write(line[0:55])

                        #if res_tuple in string_compat_cdrvic:
                            #    fo.write("HETATM"+line[6:55])
                            #else:
                            #    fo.write(line[0:55])
                         
                        if res_tuple in string_compat_cdrvic:
                            if verbose:
                                print(res, ins, res_tuple, "yes")
                            if line[17:20] == "LYS" or line[17:20] == "ARG":
                                fo.write(" 1.00 ")
                            elif line[17:20] == "HIS":
                                fo.write(" 0.10 ")
                            elif line[17:20] == "GLU" or line[17:20] == "ASP":
                                fo.write("-1.00 ")
                            else:
                                fo.write("    0 ")
                            fo.write("{0:.3f}".format(hydrophobicity_annotation[line[17:20]])+"\n")
                        else:
                            if verbose:
                                print(res, ins, res_tuple, "no")
                                print("is not in the CDR vic")
                            fo.write("    0     0\n")        

        #print stats
        return stats

##############################################################################
#CODE STARTS HERE#

if __name__ == '__main__':

        #HYDROPHOBICITY SCORING SYSTEMS
        #0: Gravy - Kyte & Doolttle (1982)
        #1: Wimley & White (1996)
        #2: Hessa et al. (2005)
        #3: Eisenberg & McLachlan (1986)
        #4: Black & Mould (1990)

        #USAGE:
        #python Annotator.py [hydrophobic scoring system] [input_file] [ab chains] [region_definition] [output_file]
        #python Annotator.py 0 examples/cristian.pdb IG results.txt
                 
        pH = 7.4    #physiological, here predetermined but could be made an argument
        annotation = sys.argv[1]    #scoring system
        input_file = sys.argv[2]    #input file name
        chains = sys.argv[3]        #Usually IG
        region_definition = sys.argv[4]  #Chothia or IMGT
        output_file = sys.argv[5]   #output file name

        CreateAnnotation(int(annotation),float(pH),input_file,output_file,chains,region_definition) #Start Main Code
