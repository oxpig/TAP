"""
The CDR Assigner code within the Therapeutic Antibody Profiler (TAP).
1. Numbers the input sequence using ANARCI (IMGT)
2. Picks out the IMGT and North CDR Strings and records amino acid by Position.
3. Returns two dictionaries, one containing the CDR strings, with lengths (tuple), and the other with numbered amino acid data.
"""

#!/usr/bin/env python

import pickle as pickle
from ABDB.AB_Utils import Accept    #Required to assign CDR or Not in a given definition
from anarci import run_anarci   #Required to number the chains
from optparse import OptionParser   #Required for arguments

##############################################################################
#USE THE FUNCTION accept() WITHIN ANARCI TO ASSIGN CDRs OR FRAMEWORK REGIONS)#

a = Accept()	#Instantiate Accept()

#SPECIFY YOUR DEFAULT NUMBERING SCHEME HERE!

a.numbering_scheme = "imgt"

#############################################################
#Called on each single sequence after ANARCI has numbered it#

def find_all_regions(output_name,numbering,Chain):

        definitions = ['imgt','north','chothia','kabat']  #list your desired definitions here
	
        regions = {}
        amino_acid_dict = {}
        cdr_length_dict = {}

        for definition in definitions:
         
            a.definition = definition
            regions[definition] = {}
            amino_acid_dict[definition] = {}
            cdr_length_dict[definition] = {}

            if Chain == "H":
                list_of_regions = ["cdrh3","fwh1", "cdrh1", "fwh2", "cdrh2", "fwh3","fwh4"]
                list_of_cdrs = ["cdrh1","cdrh2","cdrh3"]
            elif Chain == "L":
                list_of_regions = ["cdrl3","fwl1", "cdrl1", "fwl2", "cdrl2", "fwl3","fwl4"]
                list_of_cdrs = ["cdrl1","cdrl2","cdrl3"]

            for r in list_of_regions:
	
                region = ''
		
                a.set_regions([r])		# Feed each region at a time into accept
                amino_acid_dict[definition][r] = {}

                for n in range(len(numbering)):
                    if a.accept(numbering[n][0], Chain) == 1:       # If this position exists in the chain in question
                        if numbering[n][1] == '-':		# nothing to add to the string if a gap present at that number!
                            continue
                        else:		
                            region += numbering[n][1]		# use string concatenation to build up the region primary sequence
                            
                            #print r, numbering[n][0][0], numbering[n][1]       #DEBUGGING
                                            
                        if numbering[n][0][1] == ' ':
                            amino_acid_dict[definition][r][str(numbering[n][0][0])] = numbering[n][1]
                        else:
                            amino_acid_dict[definition][r][str(numbering[n][0][0])+str(numbering[n][0][1])] = numbering[n][1]
	            
                    
                regions[definition][r] = region   # We collect the entire primary sequence for each antibody region
                if r in list_of_cdrs:
                    cdr_length_dict[definition][r] = len(regions[definition][r]) 
                    
        # Returns a dictionary of regions as strings.
        return regions,amino_acid_dict,cdr_length_dict

###################################################################
#The ANARCI function#
def anarci_fun(name,sequence, ncores):
    anarci_tuple = (name,sequence)
    output = run_anarci([anarci_tuple], scheme='imgt', assign_germline = True, allowed_species = ['human','mouse'], ncpu= ncores) # Uses the new version of ANARCI, 1.2, which can do parallel! Restriction to human and mouse HMMs since some new species HMMs can throw off numbering accuracy and TAP not designed for nanobodies
    return output

###################################################################
#This is automatically called after __main__#

def main(output_name, sequence, chain, output_dest, species = "human", ncpu = 1, verbose=True):
        aa_dict = {}    #Used to store amino acid by position data
        region_dict = {}	#Used to store strings and lengths of IMGT/North CDRs
        region_dict['imgt'] = {}
        region_dict['north'] = {}

        if chain == "H":
            chain_id = "Heavy"
            list_of_regions = ["cdrh1","cdrh2","cdrh3","fwh1","fwh2","fwh3","fwh4"]
        elif chain == "L":
            chain_id = "Light"
            list_of_regions = ["cdrl1","cdrl2","cdrl3","fwl1","fwl2","fwl3","fwl4"]
        
	#################################
        output = anarci_fun(output_name,sequence, ncpu) #Submit to ANARCI, saving the output!
		    
        assert output[1] != [None]	    #If ANARCI failed, notify user and raise exception
	    
        numbering = output[1][0][0][0]		    #this is the sequence numbering part of the output

	# use accept() to determine CDR or Framework strings
        primary_seqs, amino_dict, length_dict = find_all_regions(output_name,numbering,chain)

        if verbose:
            print("REGION DICTIONARY\n")
            print(primary_seqs)

            print("\nAA BY POSIION DICTIONARY\n")
            print(amino_dict)

            print(numbering)

        #print length_dict

        with open(str(output_dest)+"/Outputs/"+str(output_name)+"_CDR_String_Data.pkl","wb") as fo:
                pickle.dump(primary_seqs,fo,protocol=pickle.HIGHEST_PROTOCOL)
        with open(str(output_dest)+"/Outputs/"+str(output_name)+"_CDR_Length_Data.pkl","wb") as fo:
                pickle.dump(length_dict,fo,protocol=pickle.HIGHEST_PROTOCOL)
        with open(str(output_dest)+"/Outputs/"+str(output_name)+"_Amino_Acid_By_Pos_Data.pkl","wb") as fo:
                pickle.dump(amino_dict,fo,protocol=pickle.HIGHEST_PROTOCOL)

        return primary_seqs, amino_dict, length_dict

###########################################################
#CODE STARTS HERE#
if __name__ == '__main__':

        parser = OptionParser()		#instantiate the argument parser
	
        #Define arguments here
	
        parser.add_option("-n", "--ncores", dest="ncores", type="int", default=1, help="number of cores")

        parser.add_option("-i", "--input", action="store", type="string", dest="input_sequence")

        parser.add_option("-c", "--chain", action="store", type="string", dest="chain", default="H")

        parser.add_option("-s", "--species", action="store", type="string", dest="current_species", default= "human")

        parser.add_option("-o", "--output", action="store",type="string",dest="output_name")

        (options, args) = parser.parse_args()

        print("--------------------------------------")
	
        #if number of cores specified, set it, else use 1
	
        if options.ncores:
            ncores = options.ncores
            print("The number of cores is set to %d " % (ncores))

        if options.input_sequence:
            input_sequence = options.input_sequence
            print("The sequence being analysed is %s " % (input_sequence))
	
        if options.output_name:
            output_name = options.output_name
            print("The output name is set to %s " % (output_name))

        if options.chain == "H":
            print("The sequence is a heavy chain, using heavy region labels.")
        elif options.chain == "L":
            print("The sequence is a light chain, using light region labels.")

        #print "The species is set to: " % (options.current_species)

        print("--------------------------------------")
	
        print(input_sequence)

        #Now call the main function to get ANARCI to do some analysis on this sequence!
        main(output_name,input_sequence,options.chain, options.current_species,ncores)

