import pickle as pickle

def main(aa_path,output_name):
    
    #LOAD IN ALL THE HEAVY REFERENCE FILES
    thisdir = os.path.dirname(os.path.realpath(__file__))
    with open(aa_path+output_name+"_H_Amino_Acid_By_Pos_Data.pkl","rb") as fi:
        test_heavy_aa_dict = pickle.load(fi)
        test_heavy_imgt_dict = test_heavy_aa_dict['imgt']
        print("Test data loaded")
    with open(os.path.join(thisdir, "dat", "Human_Reference_Dictionary_Heavy.pkl"),"rb") as fi:
        human_heavy_ref_dict = pickle.load(fi)
        print("Human data loaded")
    with open(os.path.join(thisdir, "dat", "Therapeutic_Reference_Dictionary_Heavy.pkl"),"rb") as fi:
        therapeutic_heavy_ref_dict = pickle.load(fi)
        print("Therapeutic data loaded")
    with open(os.path.join(thisdir, "dat", "Mouse_IMGT_Heavy_Germlines.pkl"),"rb") as fi:
        mouse_heavy_germ_dict = pickle.load(fi)
        print("Mouse data loaded")

    heavy_output_dict = {}

    #position_ignore_list = ['1','2','3','4','5','6','7','8','9','10','11','12','13','14','15','16']     #owing to primer unreliability
    position_ignore_list = [] #NEED TO USE DIFFERENT REFERENCE DICTS IF UNCOMMENT
    
#Establish Uniqueness
    for region in test_heavy_imgt_dict:
        if region not in heavy_output_dict:
            heavy_output_dict[region] = {}
        for position in test_heavy_imgt_dict[region]:
            if position not in position_ignore_list:
                for amino in test_heavy_imgt_dict[region][position]:
                    #print region,position,amino
                    if amino in human_heavy_ref_dict[region][position]:
                        if amino in therapeutic_heavy_ref_dict[region][position]:
                            heavy_output_dict[region][position] = 'A'
                        else:
                            heavy_output_dict[region][position] = ('B',amino)
                    else:
                        if amino in therapeutic_heavy_ref_dict[region][position]:
                            if position in mouse_heavy_germ_dict[region]:
                                if amino in mouse_heavy_germ_dict[region][position]:
                                    heavy_output_dict[region][position] = ('C',amino)
                            else:
                                heavy_output_dict[region][position] = ('D',amino)
                        else:
                            heavy_output_dict[region][position] = ('E',amino)
    print("Categories set!")    
    unobserved_ngs = 0
    

    for region in heavy_output_dict:
        for position in heavy_output_dict[region]:
            if heavy_output_dict[region][position][0] == 'E':
                print("\nThis heavy chain residue has not been seen before in human data or post phase-I therapeutics: " + str(region).upper() + ", " +str(position).upper() + ", " + str(test_heavy_imgt_dict[region][position]))
                unobserved_ngs += 1

            elif heavy_output_dict[region][position][0] == 'D':
                print("\nThis heavy chain residue has not been seen before in human data OR MOUSE GERMLINES, but has been seen in at least one post phase-I therapeutic " + str(region).upper() + ", "+str(position).upper() + ", " + str(test_heavy_imgt_dict[region][position]))

            elif heavy_output_dict[region][position][0] == 'C':
                print("\nThis heavy chain residue has not been seen before in human data but has been seen in MOUSE GERMLINES at least one post phase-I therapeutic: " + str(region).upper() + ", " +str(position).upper() + ", " + str(test_heavy_imgt_dict[region][position]))
                unobserved_ngs += 1
            elif heavy_output_dict[region][position][0] == 'B':
             print("\nThis heavy chain residue has been seen before in human data but not in post phase-I therapeutics: " + str(region).upper() + ", " +str(position).upper() + ", " + str(test_heavy_imgt_dict[region][position]))

    print("\nKEY: A = Seen in both human NGS and post phase-I therapeutics, B = Seen in human NGS but not post phase-I therapeutics, C = Not seen in human NGS but at least one post phase-I therapeutic, D = Not seen in either human NGS or post phase-I therapeutics.\n")

    print(heavy_output_dict)
    return heavy_output_dict,unobserved_ngs

if __name__ == "__main__":
    
    parser = OptionParser()         #instantiate the argument parser

    #Define arguments here

    parser.add_option("-f", "--aadict", dest="aa_path", action="store", type="string", help="Local path to the AA pkl file")

    parser.add_option("-o","--output", dest="output_name", action="store", type="string")
    (options, args) = parser.parse_args()

    if options.aa_path:
        aa_path = options.aa_path

    main(aa_path)
