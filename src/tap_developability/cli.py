####################################################################################################
####                          The Therapeutic Antibody Profiler (TAP)                           ####
####################################################################################################

#AUTHORS: Matthew IJ Raybould (1), Claire Marks (1), Konrad Krawczyk (1), Bruck Taddese (2), Alan P. Lewis (3), Alexander Bujotzek (4), Jiye Shi (5), Charlotte M Deane (1)
#
#(1) Department of Statistics (Oxford Protein Informatics Group), University of Oxford, UK
#(2) Antibody Discovery Protein Engineering, MedImmune, Cambridge, UK
#(3) Computation and Modelling Sciences, GlaxoSmithKline Research and Development, Stevenage, UK
#(4) Roche Pharma Research and Early Development, Large Molecule Research, Penzberg, Germany
#(5) Chemistry Department, UCB Pharma, Slough, UK

####################################################################################################
# REQUIRED MODULES

from tap_developability.CDR_Profiler.CDR_Assigner import main as region_and_aa_dicts
from tap_developability.Hydrophobicity_and_Charge_Profiler.Hydrophobicity_and_Charge_Assigner import CreateAnnotation as hydrophob_and_charge_calc
from tap_developability.Plotters.PSH_D3_Template import psh_graph
from tap_developability.Plotters.CDRLen_D3_Template import cdr_graph
from tap_developability.Plotters.PPC_D3_Template import ppc_graph
from tap_developability.Plotters.PNC_D3_Template import pnc_graph
from tap_developability.Plotters.SFvCSP_D3_Template import sfvcsp_graph as SFvCSP_graph
from tap_developability.structure.pdb_remove_hydrogens import pdb_remove_hydrogens
from tap_developability.structure.process_pdb import get_modelling_details
from ABDB.AbPDB import AntibodyParser
from Bio import SeqIO
import pickle as pickle
import subprocess,time,re,argparse,json,os,sys,shutil
import multiprocessing as mp
import os,glob

####################################################################################################

columns = 100
linedivide = "\n\n" + ("-"*columns) + "\n\n"

header = linedivide + """
__/\\\\\\\\\\\\\\\\\\\\\\\\\\\\___/\\\\\\\\\\\\\\\\____/\\\\\\\\\\\\\\\\\\\\____\n _\\///////\\\\/////__/\\\\\\\\\\\\\\\\\\\\\\__\\//////////\\\\___\n  _______\\/\\\\______/\\\\/////////\\\\_\\/\\\\_____\\/\\\\___\n   _______\\/\\\\_____\\/\\\\_______\\/\\\\_\\/\\\\\\\\\\\\\\\\\\/____\n    _______\\/\\\\_____\\/\\\\\\\\\\\\\\\\\\\\/\\\\_\\/////////______\n     _______\\/\\\\_____\\/\\\\/////////\\\\_\\/\\\\____________\n      _______\\/\\\\_____\\/\\\\_______\\/\\\\_\\/\\\\____________\n       _______\\/\\\\_____\\/\\\\_______\\/\\\\_\\/\\\\____________\n        _______\\///_____\\///_______\\///_\\///____________
\n\nTHE THERAPEUTIC ANTIBODY PROFILER\n
Software developed in the Oxford Protein Informatics Group, Department of Statistics, University of Oxford\n
Matthew I. J. Raybould (Oxford), Claire Marks (Oxford), Konrad Krawczyk (Oxford), Bruck Taddese (AstraZeneca), Jaroslaw Nowak (Oxford), Alan P. Lewis (GSK), Alexander Bujotzek (Roche), Jiye Shi (UCB), Charlotte M. Deane (Oxford)\n
If you are using this resource for a publication, please cite the following paper:\n
Raybould, M.I.J., Marks, C., Krawczyk, K., Taddese, B., Nowak, J., Lewis, A.P., Bujotzek, A., Shi, J. & Deane, C.M. (2019) Five Computational Developability Guidelines for Therapeutic Antibody Profiling Proceedings of the National Academy of Sciences USA, 116(10):4025-4030\n
Example usage: TAP -s QVKLQESGAELARPGASVKLSCKASGYTFTNYWMQWVKQRPGQGLDWIGAIYPGDGNTRYTHKFKGKATLTADKSSSTAYMQLSSLASEDSGVYYCARGEGNYAWFAYWGQGTTVTVSS/DIELTQSPASLSASVGETVTITCQASENIYSYLAWHQQKQGKSPQLLVYNAKTLAGGVSSRFSGSGSGTHFSLKIKSLQPEDFGIYYCQHHYGILPTFGGGTKLEIK --output TAP_example_output
""" + linedivide

####################################################################################################
# UPDATE FLAG VALUES HERE    
# Function to assign a flag colour based on the value of a TAP metric
def assign_flag(metric, value):
    
    # Total CDR Length (L)
    if metric == "L":
        if   value <  37 or  value >  63:
            return "red"
        elif value >= 37 and value <= 43:
            return "amber"
        elif value >= 55 and value <= 63:
            return "amber"
        else:
            return "green"
            
    # Patches of surface hydrophobicity (PSH)
    elif metric == "PSH":
        if   value <  95.68 or  value >  211.99:
            return "red"
        elif value >= 95.68 and value <= 110.58:
            return "amber"
        elif value >= 168.23 and value <= 211.99:
            return "amber"
        else:
            return "green"

    # Patches of positive charge (PPC)
    elif metric == "PPC":
        if   value > 2.81:
            return "red"
        elif value >= 1.13 and value <= 2.81:
            return "amber"
        else:
            return "green"
            
    # Patches of negative charge (PNC)
    elif metric == "PNC":
        if   value > 3.853:
            return "red"
        elif value >= 1.538 and value <= 3.853:
            return "amber"
        else:
            return "green"
            
    # Structural Fv Charge Symmetry Parameter (SFvCSP)
    elif metric == "SFvCSP":
        if   value < -20.0:
            return "red"
        elif value >= -5.8 and value <= -20.0:
            return "amber"
        else:
            return "green"
            
####################################################################################################

# Main function that runs TAP on a sequence
def profile_sequence(heavy_name, heavy_sequence, light_name, light_sequence, h_scale, output, web, verbose=False):

    if True:
        CDR_data_loc = os.path.join(output, "Outputs")
        Model_data_loc = os.path.join(output, "Final_Models")
        status = "Good"
        abbrev_name = heavy_name[:-2]
        print("TAP is running on sequence %s" %(abbrev_name))

        logfile = os.path.join(output, abbrev_name+"_TAP.log")
        with open(logfile,"w") as fo:
        
            fo.write("The TAP job initialised successfully for "+abbrev_name+".\nIt will calculate CDR lengths, Hydrophobicity and Charge properties, Amino Acid Usage, and Canonical Form Usage.\n\n--------------------------------------------------------------\n\n")

            if verbose: print("\nAnalysing CDRs and amino acid compositions...\n\n")
    
            if verbose: print("The Heavy Chain is analysed as follows:\n\n")
            try:
                heavy_cdr_dict, heavy_aa_dict, heavy_len_dict = region_and_aa_dicts(heavy_name,heavy_sequence,"H",output,verbose=verbose)
                fo.write("TAP managed to number the heavy chain sequence with ANARCI\n")
            except:
                print("TAP could not number the heavy chain sequence %s with ANARCI" %abbrev_name)
                fo.write("TAP failed to number the heavy chain sequence with ANARCI\n")
                return
        
            if verbose: print("\n\nThe Light Chain is analysed as follows:\n\n")
            try:
                light_cdr_dict, light_aa_dict, light_len_dict = region_and_aa_dicts(light_name,light_sequence,"L",output,verbose=verbose)
                fo.write("TAP managed to number the light chain sequence with ANARCI.\n")
            except:
                print("TAP could not number the light chain sequence %s with ANARCI" %abbrev_name)
                fo.write("TAP failed to number the light chain sequence with ANARCI.\n")
                return

            total_imgt_cdr_length = 0
            heavy_loops = ['cdrh1','cdrh2','cdrh3']
            light_loops = ['cdrl1','cdrl2','cdrl3']

            #Calculate total loop length
            for loop in heavy_loops:
                total_imgt_cdr_length += heavy_len_dict['imgt'][loop]
            for loop in light_loops:
                total_imgt_cdr_length += light_len_dict['imgt'][loop]

            fo.write("CDR lengths/sequences and amino acid compositions are stored in "+str(output)+"/Outputs/\n")

            if verbose: 
                print(linedivide + "Calling ABodyBuilder2 (ImmuneBuilder model for antibodies) to model your Fv\n\n")

            try:
                os.mkdir(abbrev_name)
                
                cmd = ["ABodyBuilder2",
                       "--heavy_sequence", heavy_sequence,
                       "--light_sequence", light_sequence,
                       "--output", os.path.join(abbrev_name, abbrev_name + ".pdb"),
                       "--n_threads", "1"]
                if verbose:
                    cmd.append("--verbose")
                    
                subprocess.run(cmd, check=True)

                #if verbose:                   
                #    subprocess.call(["ABodyBuilder2","--verbose","--heavy_sequence",heavy_sequence,"--light_sequence",light_sequence,"--output",os.path.join(abbrev_name, abbrev_name)+".pdb"])
                #else:
                #    subprocess.call(["ABodyBuilder2","--heavy_sequence",heavy_sequence,"--light_sequence",light_sequence,"--output",os.path.join(abbrev_name, abbrev_name)+".pdb"])

                fo.write("ABodyBuilder2 (ImmuneBuilder) was able to generate a model for this heavy/light chain pairing\n")
                
                try:
                    input_pdb = os.path.join(abbrev_name, abbrev_name)+".pdb"
                    pdb_remove_hydrogens(input_pdb)
                    print("Removed all Hydrogens from ABodyBuilder2 model")
                    
                except Exception as e:
                    print(e)

            except Exception as e:
                print("ERROR: ABodyBuilder2 (ImmuneBuilder) failed to generate a model for your antibody")
                fo.write("ABodyBuilder2 (ImmuneBuilder) was unable to generate a model for this heavy/light chain pairing\n")
                print(e)
                return

            try:
                # Generate modelling_details.jsonp file (Now a separate step from ImmuneBuilder)
                modelling_details = get_modelling_details(os.path.join(abbrev_name, abbrev_name)+".pdb",type='antibody',save=True)
                fo.write("Saved modelling_details.jsonp for ABodyBuilder2 (ImmuneBuilder) model\n")
               
            except Exception as e:
                print("ERROR: Failed to process output PDB. " + str(e))

            if os.path.exists(os.path.join("Raw_Model_Outputs", abbrev_name)):
                shutil.rmtree(os.path.join("Raw_Model_Outputs", abbrev_name))
            subprocess.call(["mv",abbrev_name,"Raw_Model_Outputs/"+str(heavy_name[:-2])])
            subprocess.call(["cp","Raw_Model_Outputs/"+str(heavy_name[:-2])+"/"+abbrev_name+".pdb","Final_Models/"+str(heavy_name[:-2])+"_ABodyBuilder2_Model.pdb"])
            subprocess.call(["cp","Raw_Model_Outputs/"+str(heavy_name[:-2])+"/modelling_details.jsonp","Final_Models/"+str(heavy_name[:-2])+"_ABodyBuilder2_Model_Details.json"])
            subprocess.call(["cp","Raw_Model_Outputs/"+str(heavy_name[:-2])+"/sequence_liabilities.csv","Final_Models/"+str(heavy_name[:-2])+"_ABodyBuilder2_Sequence_Liabilities.json"])

            if verbose: 
                print(linedivide + "ABodyBuilder2 (ImmuneBuilder) successfully modelled your Fv. Now assigning canonical forms to the loops...\n\n")
        
            if verbose:
                print(linedivide + "Finally, calculating surface hydrophobicity and charge properties for your Fv at pH 7.4 (with salt-bridge correction)...\n\n")

            hydrophob_and_charge_dict = hydrophob_and_charge_calc(h_scale, 7.4, os.path.join(Model_data_loc, abbrev_name+"_ABodyBuilder2_Model.pdb"), os.path.join(output, "Outputs", abbrev_name+"_hydrophobicity_and_charge_dict.pkl"), "IG", "imgt", output, verbose=verbose)

            fo.write("TAP was able to calculate PSH, PPC, PNC, and SFvCSP scores for your model structure.\n")
        
            PSH = hydrophob_and_charge_dict[h_scale]['Patch_Hydrophob_CDR']
            PPC = hydrophob_and_charge_dict[h_scale]['Patch_Pos_Charge_CDR']
            PNC = hydrophob_and_charge_dict[h_scale]['Patch_Neg_Charge_CDR']
            SFvCSP = hydrophob_and_charge_dict[h_scale]['Net Heavy Fv Charge']*hydrophob_and_charge_dict[h_scale]['Net Light Fv Charge']

            ###############################################################################################################

            fv_tap_dictionary = {}
            fv_tap_dictionary['name'] = abbrev_name
            fv_tap_dictionary['HCDRs'] = heavy_cdr_dict
            fv_tap_dictionary['LCDRs'] = light_cdr_dict
            fv_tap_dictionary['H3 Length'] = heavy_len_dict['imgt']['cdrh3']
            fv_tap_dictionary['Total CDR Length'] = total_imgt_cdr_length
            fv_tap_dictionary['Hydrophobicity and Charge'] = hydrophob_and_charge_dict
            
            fv_tap_dictionary['Flags'] = { "L"     : assign_flag("L", total_imgt_cdr_length),
                                           "PSH"   : assign_flag("PSH", PSH),
                                           "PPC"   : assign_flag("PPC", PPC),
                                           "PNC"   : assign_flag("PNC", PNC),
                                           "SFvCSP": assign_flag("SFvCSP", SFvCSP) }
                                           
            fo.write("\n\nSummary Statistics for %s:\n" %(abbrev_name))
            fo.write("    IMGT H3 Length: %d\n" %(fv_tap_dictionary['H3 Length']))
            fo.write("    Total IMGT CDR Length: %d (%s flag)\n" %(fv_tap_dictionary['Total CDR Length'], fv_tap_dictionary['Flags']['L'].upper()))
            fo.write("    Patch CDR Surface Hydrophobicity score is: %f (%s flag)\n" %(fv_tap_dictionary['Hydrophobicity and Charge'][h_scale]['Patch_Hydrophob_CDR'], fv_tap_dictionary['Flags']['PSH'].upper()))
            fo.write("    Patch CDR Positive Charge score is: %f (%s flag)\n" %(fv_tap_dictionary['Hydrophobicity and Charge'][h_scale]['Patch_Pos_Charge_CDR'], fv_tap_dictionary['Flags']['PPC'].upper()))
            fo.write("    Patch CDR Negative Charge score is: %f (%s flag)\n" %(fv_tap_dictionary['Hydrophobicity and Charge'][h_scale]['Patch_Neg_Charge_CDR'], fv_tap_dictionary['Flags']['PNC'].upper()))
            fo.write("    SFvCSP score is: %f (%s flag)\n" %(fv_tap_dictionary['Hydrophobicity and Charge'][h_scale]['Net Heavy Fv Charge']*fv_tap_dictionary['Hydrophobicity and Charge'][h_scale]['Net Light Fv Charge'], fv_tap_dictionary['Flags']['SFvCSP'].upper()))

            # Populate the output graphs!
            # Only if being run for the web server
            if web:
                from tap_developability.Plotters.PSH_D3_Template import psh_graph
                from tap_developability.Plotters.CDRLen_D3_Template import cdr_graph
                from tap_developability.Plotters.PPC_D3_Template import ppc_graph
                from tap_developability.Plotters.PNC_D3_Template import pnc_graph
                from tap_developability.Plotters.SFvCSP_D3_Template import sfvcsp_graph as SFvCSP_graph
            
                flag2hex = { "red": "#FF0000", "amber": "#FFA500", "green": "#5CBE67" }
            
                #PSH GRAPH
                psh_graph['data']['data01'][0][5] = fv_tap_dictionary['Hydrophobicity and Charge'][0]['Patch_Hydrophob_CDR']
                psh_graph['data']['data01'][1][5] = fv_tap_dictionary['Hydrophobicity and Charge'][0]['Patch_Hydrophob_CDR']
                psh_graph['axes'][0]['lines'][4]['color'] = flag2hex[fv_tap_dictionary['Flags']['PSH']]       

                with open(os.path.join(output, "PSH_D3_Template.json"),"w") as fo4:
                    json.dump(psh_graph,fo4)

                #CDR GRAPH
                cdr_graph['data']['data01'][0][5] = fv_tap_dictionary['Total CDR Length']        #was 3 before lower bound too
                cdr_graph['data']['data01'][1][5] = fv_tap_dictionary['Total CDR Length']
                cdr_graph['axes'][0]['lines'][4]['color'] = flag2hex[fv_tap_dictionary['Flags']['L']]

                with open(os.path.join(output, "CDRLen_D3_Template.json"),"w") as fo4:
                    json.dump(cdr_graph,fo4)

                #PPC GRAPH
                ppc_graph['data']['data01'][0][3] = fv_tap_dictionary['Hydrophobicity and Charge'][0]['Patch_Pos_Charge_CDR']
                ppc_graph['data']['data01'][1][3] = fv_tap_dictionary['Hydrophobicity and Charge'][0]['Patch_Pos_Charge_CDR']
                ppc_graph['axes'][0]['lines'][2]['color'] = flag2hex[fv_tap_dictionary['Flags']['PPC']]

                with open(os.path.join(output, "PPC_D3_Template.json"),"w") as fo4:
                    json.dump(ppc_graph,fo4)

                #PNC GRAPH
                pnc_graph['data']['data01'][0][3] = fv_tap_dictionary['Hydrophobicity and Charge'][0]['Patch_Neg_Charge_CDR']
                pnc_graph['data']['data01'][1][3] = fv_tap_dictionary['Hydrophobicity and Charge'][0]['Patch_Neg_Charge_CDR']
                pnc_graph['axes'][0]['lines'][2]['color'] = flag2hex[fv_tap_dictionary['Flags']['PNC']]

                with open(os.path.join(output, "PNC_D3_Template.json"),"w") as fo4:
                    json.dump(pnc_graph,fo4)

                #SFvCSP GRAPH
                SFvCSP_graph['data']['data01'][0][3] = SFvCSP
                SFvCSP_graph['data']['data01'][1][3] = SFvCSP
                SFvCSP_graph['axes'][0]['lines'][2]['color'] = flag2hex[fv_tap_dictionary['Flags']['SFvCSP']]       
    
                with open(os.path.join(output, "SFvCSP_D3_Template.json"),"w") as fo4:
                    json.dump(SFvCSP_graph,fo4)
 
        return fv_tap_dictionary
    else:
        print("TAP failed for sequence %s" %(heavy_name[:-2]))
        return {}


def tap_protocol_model_mode(model_path,h_scale,output,web,verbose):  #user supplies the directory where all the models sit

    model_name = model_path.split('/')[-1][:-4]
    full_model_root = "/".join(os.path.abspath(model_path).split('/')[0:-1])

    p = AntibodyParser(QUIET=True)
    p.set_numbering_scheme('imgt'); p.set_region_definition('imgt')

    try:
        s = p.get_antibody_structure(model_path[:-4],model_path)
        # Additional argument for modified ABDB version
        #s = p.get_antibody_structure(model_path[:-4],model_path,allowed_species=["human","mouse"])
        

        fab = s[0]["HL"]

        tot = 0

        for cdr in fab.get_CDRs():
            for res in cdr.get_residues():
                tot += 1

        s.save(full_model_root+"/Final_Models/"+model_name+".pdb")

        #Calculate charge/hydrophobicity properties
        hydrophob_and_charge_dict = hydrophob_and_charge_calc(h_scale, 7.4, model_path, full_model_root+"/tmp/"+model_name+"_hydrophobicity_and_charge_dict.pkl", "IG", "imgt", output, verbose=verbose)

        fv_tap_dictionary = {}
        fv_tap_dictionary['name'] = model_name
        fv_tap_dictionary['Tot_CDR_Len'] = tot
        fv_tap_dictionary['PSH'] = hydrophob_and_charge_dict[0]['Patch_Hydrophob_CDR']
        fv_tap_dictionary['PPC'] = hydrophob_and_charge_dict[0]['Patch_Pos_Charge_CDR']
        fv_tap_dictionary['PNC'] = hydrophob_and_charge_dict[0]['Patch_Neg_Charge_CDR']
        fv_tap_dictionary['SFvCSP'] = hydrophob_and_charge_dict[0]['SFvCSP']

        return fv_tap_dictionary
    except:
        fv_tap_dictionary = {}
        return fv_tap_dictionary

####################################################################################################
####################################################################################################
####################################################################################################

def main():

    print(header)

    # Set up argument parser
    parser = argparse.ArgumentParser(description="TAP Required Arguments")

    parser.add_argument('--hscale',dest='h_scale',default=0,help='Hydrophobicity Scale: 0 for Kyte and Doolittle, 1 for Whimley and White, 2 for Hessa et al, 3 for Eisenberg and McLachlan, 4 for Black and Mould. Defaults to Kyte and Doolittle.')
    parser.add_argument('--name',dest='name',default='Fv1',help='Sequence or dataset name. Defaulted to Fv1 for a single sequence.')
    parser.add_argument('--output',dest='output',help='The folder to which TAP should send all outputs',default='TAP_output',type=os.path.abspath)
    parser.add_argument('--web','-w',action='store_true',default=False, help="Flag that this is being running for the web front end. JSON files will be written.", dest="web")
    parser.add_argument('--verbose','-v',action='store_true',default=False, help="Turns on verbose output. Only for runs using 1 core.", dest="verbose")
    parser.add_argument('--ncores',dest='ncores',default=1,help='The number of cores TAP should use for this run.')

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--seq','-s',dest='sequence',help='Paired antibody sequence for TAP analysis - in the form "[Heavy Seq]/[Light Seq]"')
    group.add_argument('--file','-f',dest='file',help='A file containing multiple antibody sequences in FASTA format in the form "[Heavy Seq]/[Light Seq]".', type=os.path.abspath)
    group.add_argument('--models','-m',dest='model_folder',help='A folder containing antibody models for processing through TAP', type=os.path.abspath)

    args = parser.parse_args()

    h_scale = int(args.h_scale)
    output = str(args.output)
    web = args.web
    verbose = args.verbose
    ncores = int(args.ncores)
    start = time.time()

    # Make output directory if it doesn't already exist
    if os.path.exists(output) is False:
        os.makedirs(output)
    os.chdir(output)
    if os.path.exists(os.path.join(output, "Outputs")) is False:
        os.mkdir("Outputs")
    if os.path.exists(os.path.join(output, "Raw_Model_Outputs")) is False:
        os.mkdir("Raw_Model_Outputs")
    if os.path.exists(os.path.join(output, "Final_Models")) is False:
        os.mkdir("Final_Models")

    #print "Outputs will be written to the following directory: " +output

    if h_scale == 0:
        print("The hydrophobicity scale is set to Kyte & Doolittle")
    elif h_scale == 1:
        print("The hydrophobicity scale is set to Whimley & White")
    elif h_scale == 2:
        print("The hydrophobicity scale is set to Hessa et al.")
    elif h_scale == 3:
        print("The hydrophobicity scale is set to Eisenberg & McLachlan")
    elif h_scale == 4:
        print("The hydrophobicity scale is set to Black & Mould")

    if args.name:
        name = str(args.name)

    sequences = {}
    # Single sequence input
    if args.sequence:
        twin_seq = str(args.sequence)
        split_seq = re.split(r"/",twin_seq)
        heavy_name,heavy_chain = (name+"_H",split_seq[0].upper())
        light_name,light_chain = (name+"_L",split_seq[1].upper())
        print("You have chosen the single sequence option.\nSequence name is: "+name+"\nHeavy chain is: "+str(heavy_chain)+"\nLight chain is: "+str(light_chain))
        print(linedivide)
    
        sequences[name] = {"heavy_name": heavy_name,
                           "heavy_chain": heavy_chain,
                           "light_name": light_name,
                           "light_chain": light_chain}

        results_dict = {name: profile_sequence(heavy_name,heavy_chain,light_name,light_chain,h_scale,output,web,verbose)}
    
        with open("TAP_Results_SingleSeqEntry_"+name+".json","w") as fo:
            json.dump(results_dict,fo)

    # Fasta file input
    elif args.file:
        results_dict = {}
        print("You have chosen to supply your sequences in a FASTA file.")
    
        file_dest = args.file
        try:
            for line in SeqIO.parse(file_dest,"fasta"):
                twin_seq = str(line.seq)
                try:
                    split_seq = re.split(r"/",twin_seq)
                except:
                    sys.exit("Failed to split heavy and light chain sequences. Ensure they are separated by a '/' for each case.")

                heavy_name,heavy_chain = (line.id+"_H",split_seq[0])
                light_name,light_chain = (line.id+"_L",split_seq[1])
            
                sequences[line.id] = {"heavy_name": heavy_name,
                                      "heavy_chain": heavy_chain,
                                      "light_name": light_name,
                                      "light_chain": light_chain}
                                  
            print("The fasta file provided contains %d sequences." %(len(sequences)))
            print("TAP will use %d core(s)." %(ncores))
            print(linedivide)
        except:
            sys.exit("Error: please ensure you have supplied your sequences in fasta format.")
        
        if ncores <= 1:
            for seqid in sequences:
                heavy_name = sequences[seqid]["heavy_name"]
                heavy_chain = sequences[seqid]["heavy_chain"]
                light_name = sequences[seqid]["light_name"]
                light_chain = sequences[seqid]["light_chain"]
                results_dict[seqid] = profile_sequence(heavy_name,heavy_chain,light_name,light_chain,h_scale,output,web,verbose)
        else:
            job_params = {}
            for seqid in sequences:
                job_params[seqid] = [sequences[seqid]["heavy_name"], sequences[seqid]["heavy_chain"], sequences[seqid]["light_name"], sequences[seqid]["light_chain"], h_scale, output, web, verbose]
            pool = mp.Pool(ncores)
            j_list  = [ pool.apply_async( profile_sequence, args = (blah) ) for blah in list(job_params.values()) ]
            mp_results = [ j.get() for j in j_list ]
        
            results_dict = {}
            for r in mp_results:
                if r:
                    results_dict[r['name']] = r
    
        with open("TAP_Results_Multientry.json","w") as fo:
                json.dump(results_dict,fo)

    elif args.model_folder:
        results_dict = {}
        print("You are running TAP on a set of precomputed Models.")

        job_params = {}

        for pdb in glob.glob(args.model_folder+"/*pdb"):
            job_params[pdb] = [pdb,h_scale,output,web,verbose]

        subprocess.call(["mkdir",args.model_folder+"/Final_Models/"])
        subprocess.call(["mkdir",args.model_folder+"/tmp/"])

        pool = mp.Pool(ncores)
        j_list = [ pool.apply_async(tap_protocol_model_mode, args = (blah) ) for blah in list(job_params.values())]
        mp_results = [ j.get() for j in j_list ]

        results_dict = {}
        for r in mp_results:
            if r:
                results_dict[r['name']] = {}
                results_dict[r['name']]['Tot_CDR_Len'] = r['Tot_CDR_Len']
                results_dict[r['name']]['PSH'] = r['PSH']
                results_dict[r['name']]['PPC'] = r['PPC']
                results_dict[r['name']]['PNC'] = r['PNC']
                results_dict[r['name']]['SFvCSP'] = r['SFvCSP']

        print("Job Complete!")

        with open("TAP_Results_Multientry.json","w") as fo:
            json.dump(results_dict,fo)

    elapsed = (time.time() - start)
    print(linedivide)
    print("TAP is Complete! It took %.2fs running on %d core(s).\n" %(elapsed, ncores))
    
    # Print results summary
    if args.sequence or args.file:
        for seqid in sequences:
            if seqid in results_dict and results_dict[seqid] != {}:
                print("Summary Statistics for %s:\n" %(seqid))
                print("    IMGT H3 Length: %d" %(results_dict[seqid]['H3 Length']))
                print("    Total IMGT CDR Length: %d (%s flag)" %(results_dict[seqid]['Total CDR Length'], results_dict[seqid]['Flags']['L'].upper()))
                print("    Patch CDR Surface Hydrophobicity score is: %f (%s flag)" %(results_dict[seqid]['Hydrophobicity and Charge'][h_scale]['Patch_Hydrophob_CDR'], results_dict[seqid]['Flags']['PSH'].upper()))
                print("    Patch CDR Positive Charge score is: %f (%s flag)" %(results_dict[seqid]['Hydrophobicity and Charge'][h_scale]['Patch_Pos_Charge_CDR'], results_dict[seqid]['Flags']['PPC'].upper()))
                print("    Patch CDR Negative Charge score is: %f (%s flag)" %(results_dict[seqid]['Hydrophobicity and Charge'][h_scale]['Patch_Neg_Charge_CDR'], results_dict[seqid]['Flags']['PNC'].upper()))
                print("    SFvCSP score is: %f (%s flag)" %(results_dict[seqid]['Hydrophobicity and Charge'][h_scale]['Net Heavy Fv Charge']*results_dict[seqid]['Hydrophobicity and Charge'][h_scale]['Net Light Fv Charge'], results_dict[seqid]['Flags']['SFvCSP'].upper()))
                print()
            else:
                print("TAP crashed on sequence %s\n" %(seqid))
    
        print(linedivide)


if __name__ == "__main__":
    main()
