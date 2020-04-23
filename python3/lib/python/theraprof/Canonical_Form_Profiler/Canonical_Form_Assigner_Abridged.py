import os,glob,subprocess,json
import pickle as pickle
import ntpath
from ABDB.AbPDB import AntibodyParser

p = AntibodyParser(QUIET=True)
p.set_numbering_method('anarci')
p.set_region_definition('north')
p.set_numbering_scheme('imgt')

##########################################

def path_leaf(path):
        head,tail = ntpath.split(path)
        return tail or ntpath.basename(head)

def compare_canonicals(cdr,ref_dict,summ_table,liss,pdb_present_dict,pdb_absent_dict,num_unclustered,num_fread_failure,num_pdb_absent,verbose=True):
        dict_label = cdr[3:].upper()
        
        if os.stat(summ_table).st_size < 2:
                liss[dict_label] = "FREAD Failure"
                num_unclustered += 1
                num_fread_failure += 1
                if verbose: print("FREAD failed to assign your loop")

        else:
                with open(summ_table,"r") as fi:
                        a = fi.readline()
                        assigned = False
                        if verbose: print("PDB used to model "+str(cdr).upper() + " is: " + str(a[0:4].upper()) + ", Chain: " + str(a[4].upper()))

                        if dict_label == "L1":
                                if a[0:4].upper() == "1A14" or a[0:4].upper() == "5UXQ":    #problem pdbs
                                        a = fi.readline()

                                        if verbose: print("PDB Not Assigned, instead using: " + str(a[0:4].upper()) + " " + str(a[4].upper()))
                        """
                        #Updated Feb 2019. No longer using this function.
                        for canonical in ref_dict[dict_label]:
                                for entry in ref_dict[dict_label][canonical]:
                                        if entry[0] == a[0:4].upper() and entry[1] == a[4].upper() and canonical != "UC":
                                                for can in name_converter[dict_label]:
                                                        if can[0] == canonical:
                                                                canonical = can[1]
                                                print "Its canonical form is: " + str(canonical) + " as of December 2017."
                                                liss[dict_label] = canonical 
                                                pdb_present_dict[(a[0:4].upper(),a[4].upper(),dict_label)] = 1
                                                assigned = True

                                        elif entry[0] == a[0:4].upper() and entry[1] == a[4].upper() and canonical == "UC":
                                                print "Its canonical form is: " + str(canonical) + " as of December 2017."
                                                liss[dict_label] = canonical
                                                pdb_present_dict[(a[0:4].upper(),a[4].upper(),dict_label)] = 1
                                                assigned = True
                                                num_unclustered += 1
                        """
                        #Using downloadable imgt_north dictionaries from SCALOP. Take the last entry of the tuple as the database.

                        for canonical in ref_dict[dict_label]:
                                for entry in ref_dict[dict_label][canonical]['Cluster members']:
                                        if entry[0:4] == a[0:4].lower() and entry[-1] == a[4].upper() and canonical != "UC":
                                                if verbose: print("Its canonical form is: " + str(canonical) + " as of December 2018.")
                                                liss[dict_label] = canonical + " (" + entry.upper() +")"
                                                pdb_present_dict[(a[0:4].upper(),a[4].upper(),dict_label)] = 1
                                                assigned = True
                                        elif entry[0:4] == a[0:4].lower() and entry[-1] == a[4].upper() and canonical == "UC":
                                                if verbose: print("Unclustered as of December 2018")
                                                liss[dict_label] = canonical + " (" + entry.upper() +")"
                                                pdb_present_dict[(a[0:4].upper(),a[4].upper(),dict_label)] = 1
                                                assigned = True
                                                num_unclustered += 1
                        if assigned == False:
                                pdb_absent_dict[(a[0:4].upper(),a[4].upper(),dict_label)] = 1
                                num_unclustered += 1
                                num_pdb_absent += 1

        return liss,pdb_present_dict,pdb_absent_dict,num_unclustered,num_fread_failure,num_pdb_absent
#os.chdir("/data/flicker/raybould/All_Files_Rotation/MODELS/JARO_MODELS_IMGT_ABB_PEARS/")
def main(cdr_path,pdb_path,output_name,FREAD_loc,verbose=True):
        if verbose:
            print("Canonical Form Predictor initialised")
        num_unclustered = 0
        num_fread_failure = 0
        num_pdb_absent = 0

        pdb_name = path_leaf(pdb_path)  #This will be the ABB model we feed in

        root_pdb_name = pdb_name[:-4]

        with open(os.path.join(str(cdr_path), str(output_name)+"_H_CDR_String_Data.pkl"),"rb") as fi:
                heavy_cdr_data = pickle.load(fi)  #This will contain heavy North CDR strings

        with open(os.path.join(str(cdr_path), str(output_name)+"_L_CDR_String_Data.pkl"),"rb") as fi:
                light_cdr_data = pickle.load(fi)  #This will contain light North CDR strings
        
        #No longer needed. Use SCALOP databases (last entry of tuple)
        #with open("/data/greenheron/apps/sabdab-sabpred-platform/sabdab-sabpred/code/TAP/lib/python/theraprof/Canonical_Form_Profiler/Cluster_Name_Converter_Dec17.json","r") as fi:
        #        name_converter = json.load(fi)
        
        liss = {}
        pdb_absent_dict = {}
        pdb_present_dict = {}
        liss["H1"] = {}; liss["H2"] = {}; liss["L1"] = {}; liss["L2"] = {}; liss["L3"] = {}
        
        #Grab structure and CDRs
        s = p.get_antibody_structure('Input_Fv',pdb_path)
        heavy = s[0]["H"]
        light = s[0]["L"]
        cdrh1 = heavy_cdr_data['north']['cdrh1']; cdrh2 = heavy_cdr_data['north']['cdrh2']; cdrl1 = light_cdr_data['north']['cdrl1']; cdrl2 = light_cdr_data['north']['cdrl2']; cdrl3 = light_cdr_data['north']['cdrl3']  #we use North CDR definitions

        #Perform FREAD on all separate loops...
        """
        print "Performing FREAD on "+str(output_name)+": Loop H1..."
        subprocess.call(["pyfread",str(FREAD_loc)+"db_CDRH1/",pdb_path,"23",cdrh1,"--chain","H","--summary=./temp/"+str(root_pdb_name)+"_cdrh1_summary_table.txt"])

        print "Finished Loop H1. Now on to H2..."
        subprocess.call(["pyfread",str(FREAD_loc)+"db_CDRH2/",pdb_path,"54",cdrh2,"--chain","H","--summary=./temp/"+str(root_pdb_name)+"_cdrh2_summary_table.txt"])

        print "Finished Loop H2. Now on to L1..."
        subprocess.call(["pyfread",str(FREAD_loc)+"db_CDRL1/",pdb_path,"23",cdrl1,"--chain","L","--summary=./temp/"+str(root_pdb_name)+"_cdrl1_summary_table.txt"])

        print "Finished Loop L1. Now on to L2..."
        subprocess.call(["pyfread",str(FREAD_loc)+"db_CDRL2/",pdb_path,"54",cdrl2,"--chain","L","--summary=./temp/"+str(root_pdb_name)+"_cdrl2_summary_table.txt"])

        print "Finished Loop L2. Finally, L3..."
        subprocess.call(["pyfread",str(FREAD_loc)+"db_CDRL3/",pdb_path,"104",cdrl3,"--chain","L","--summary=./temp/"+str(root_pdb_name)+"_cdrl3_summary_table.txt"])

        print "Finished Loop L3.\n"
        """

        #Now populate the LISS dictionary...

        pdb_present_dict = {}
        pdb_absent_dict = {}


        #Update with latest database frequently
        thisdir = os.path.dirname(os.path.realpath(__file__))
        with open(os.path.join(thisdir, "dat", "PDB_Reference_Data_Dec18.pkl"),"rb") as fi:
                ref = pickle.load(fi)
                
                cdrs = ['cdrh1','cdrh2','cdrl1','cdrl2','cdrl3'] #not cdrh3

                for cdr in cdrs:
                        liss,pdb_present_dict,pdb_absent_dict,num_unclustered,num_fread_failure,num_pdb_absent = compare_canonicals(cdr,ref,"./Raw_Model_Outputs/"+str(output_name)+"/templates/fread/"+(cdr.upper())+"_decoys/"+(cdr.upper())+"_summary.table",liss,pdb_present_dict,pdb_absent_dict,num_unclustered,num_fread_failure,num_pdb_absent,verbose=verbose)  #will update for each cdr

        liss['Present'] = {}
        liss['Absent'] = {}
        
        #print pdb_present_dict
        #print pdb_absent_dict

        for entry in pdb_present_dict:
            liss['Present'][entry[2]] = (str(entry[0])+str(entry[1]))
        
        for entry in pdb_absent_dict:
            liss['Absent'][entry[2]] = (str(entry[0])+str(entry[1]))

        #print liss

        liss['Number Unclustered'] = num_unclustered
        liss['Number FREAD Failure'] = num_fread_failure
        liss['Number PDB Absent'] = num_pdb_absent

        #print liss['Absent'],liss['Present']
        if verbose:
            print("\nFinished populating LISS dictionary for "+str(root_pdb_name))

        with open(os.path.join(cdr_path, output_name+"_CanonicalForms.pkl"),"wb") as fo:
                pickle.dump(liss,fo,protocol=pickle.HIGHEST_PROTOCOL)
       
        if verbose:
            print("\nCanonical form summary file written to %s" %(cdr_path))

        return liss

###########################################################
#CODE STARTS HERE#                                                          
if __name__ == '__main__':

        parser = OptionParser()                #instantiate the argument parser
        
        #Define arguments here
        
        parser.add_option("-p", "--cdrpath", dest="cdr_path", action="store", type="string", help="Local path to the CDR pkl file")
        parser.add_option("-s", "--structure", action="store", type="string", dest="pdb_path", help="Local path to the PDB file of the Fv model")
        parser.add_option("-o", "--output", action="store",type="string",dest="output_name",default="./temp/Canonicals.pkl")
        parser.add_option("-f", "--FREAD", action="store",type="string",dest="FREAD_loc",default="/data/flicker/raybould/SAbDab-SAbPred-system_repo/code/ABodyBuilder/lib/python/abmod/template_selection/dat/", help="Absolute path to your FREAD template_selection database: /path/to/FREAD/template_selection/dat/")
        
        (options, args) = parser.parse_args()

        print("--------------------------------------")

        if options.cdr_path:
                local_cdr_path = options.cdr_path

        if options.pdb_path:
                local_pdb_path = options.pdb_path
                print("The structure being analysed is %s " % (input_sequence))
        
        if options.output_name:
                output_name = options.output_name
                print("The output path is set to %s " % (output_name))

        if options.FREAD_loc:
                FREAD_loc = options.FREAD_loc
                print("The root path to your FREAD databases is set to %s " % (FREAD_loc))

        if FREAD_loc[:-1] != "/":
                FREAD_loc = str(FREAD_loc) + "/"

        print("--------------------------------------")

        main(local_cdr_path,local_pdb_path,output_name,FREAD_loc)
