"""
The CDR Assigner code within the Therapeutic Antibody Profiler (TAP).
1. Numbers the input sequence using ANARCI (IMGT)
2. Picks out the IMGT and North CDR Strings and records amino acid by Position.
3. Returns two dictionaries, one containing the CDR strings, with lengths (tuple), and the other with numbered amino acid data.
"""

import pickle as pickle
from antibody_utils.regions import get_region    #Required to assign CDR or Not in a given definition
from tap_developability.numbering import number_sequence   #Required to number the chains

#############################################################
#Called on each single sequence after ANARCI has numbered it#

def find_all_regions(output_name,numbered,Chain):

        definitions = ['imgt','north','chothia','kabat']  #list your desired definitions here
	
        regions = {}
        amino_acid_dict = {}
        cdr_length_dict = {}

        for definition in definitions:
         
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
                regions[definition][r] = ''
                amino_acid_dict[definition][r] = {}

            # Assign each position on its own, as ABDB's Accept did, so that
            # the CDRs match TAP's previous output.
            for position, residue in numbered:
                r = get_region(position, Chain, scheme="imgt", definition=definition)
                if r is None:
                    continue
                regions[definition][r] += residue   # We collect the entire primary sequence for each antibody region
                amino_acid_dict[definition][r][str(position)] = residue

            for r in list_of_regions:
                if r in list_of_cdrs:
                    cdr_length_dict[definition][r] = len(regions[definition][r])
                    
        # Returns a dictionary of regions as strings.
        return regions,amino_acid_dict,cdr_length_dict

###################################################################
#Called by TAP on each chain#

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
        numbered = number_sequence(output_name,sequence, ncpu) #Submit to ANARCI; raises NumberingError if it fails

	# use get_region() to determine CDR or Framework strings
        primary_seqs, amino_dict, length_dict = find_all_regions(output_name,numbered,chain)

        if verbose:
            print("REGION DICTIONARY\n")
            print(primary_seqs)

            print("\nAA BY POSIION DICTIONARY\n")
            print(amino_dict)

            print(numbered.numbering)

        #print length_dict

        with open(str(output_dest)+"/Outputs/"+str(output_name)+"_CDR_String_Data.pkl","wb") as fo:
                pickle.dump(primary_seqs,fo,protocol=pickle.HIGHEST_PROTOCOL)
        with open(str(output_dest)+"/Outputs/"+str(output_name)+"_CDR_Length_Data.pkl","wb") as fo:
                pickle.dump(length_dict,fo,protocol=pickle.HIGHEST_PROTOCOL)
        with open(str(output_dest)+"/Outputs/"+str(output_name)+"_Amino_Acid_By_Pos_Data.pkl","wb") as fo:
                pickle.dump(amino_dict,fo,protocol=pickle.HIGHEST_PROTOCOL)

        return primary_seqs, amino_dict, length_dict
