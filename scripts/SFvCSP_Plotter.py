import os,glob
import json
import numpy as np
import matplotlib
matplotlib.use('agg')
import matplotlib.pyplot as plt
import mpld3
import os

#####################################

def generate_normalised_arrays(dict):
	
	cdrhasa_array = []
	
	for therapeutic in dict:
		cdrhasa_array.append(dict[therapeutic])
	
	weights = np.ones_like(cdrhasa_array)/len(cdrhasa_array)
	npcdrhasa_array = np.asarray(cdrhasa_array)

	return npcdrhasa_array, weights

def plot_overlapping_hists(ther_cdrhasa,ther_weights,red_lower,amber_lower):
    plt.rc('font',size = 15)
    plt.rc('axes',titlesize = 15)
    plt.rc('axes', labelsize = 15)
    plt.rc('xtick',labelsize = 15)
    plt.rc('ytick',labelsize = 15)
    plt.rc('legend',fontsize = 15)
    plt.rc('figure', titlesize = 15)
        
    fig,ax = plt.subplots()
    bins=30
	
    ax.hist(ther_cdrhasa, bins, weights=ther_weights,color='blue',alpha=0.60,edgecolor='black',linewidth=1.0,label='Therapeutics')
    plt.xlim(-40,40)
    ax.axvline(red_lower,c='red',linestyle='dashed')   #lower red flag
    ax.axvline(amber_lower,c='orange',linestyle='dashed')    #lower amber flag
    ax.axvline(0,c='black')   #A placeholder for the "currently tested antibody" line     NB: all above values will need correction
    mpld3.save_json(fig,'SFvCSP_SingleGraph.json')
    mpld3.save_html(fig,'SFvCSP_SingleGraph.html')
#####################################	

if __name__ == '__main__':
    acceptable_answers = ['0','1','2','3','4']	

	#Load in the therapeutic data and generate the appropriate arrays
    with open('TAP_ABL_June22.json','r') as fi:
        data_ther = json.load(fi)
        SFvCSP_data = {}
        for ab in data_ther:
            SFvCSP_data[ab] = data_ther[ab]['SFvCSP']

        red_lower = np.percentile([SFvCSP_data[x] for x in SFvCSP_data],0)
        amber_lower = np.percentile([SFvCSP_data[x] for x in SFvCSP_data],5)
        therapeutic_array, therapeutic_weights = generate_normalised_arrays(SFvCSP_data)

	#Load in the NGS data and generate the appropriate arrays
        #with open('./Jaro_Patch_Negative_CDR.pkl','rb') as fi:
	#	data_jaro_ngs = pickle.load(fi)
	#	jaro_ngs_array, jaro_ngs_weights = generate_normalised_arrays(data_jaro_ngs)

	#Plot the overlapping histogram
    plot_overlapping_hists(therapeutic_array,therapeutic_weights,red_lower,amber_lower)
    with open("SFvCSP_SingleGraph.json","r") as fi:
        jason = json.load(fi)
        jason['height'] = 400.0
        jason['width'] = 400.0
        for i in range(len(jason['axes'][0]['lines'])):
            jason['axes'][0]['lines'][i]['linewidth'] = 3
            jason['axes'][0]['lines'][i]['coordinates'] = 'data'
        jason['data']['data01'][0] = [red_lower, 0, amber_lower, 0] #red lower, y1, amber lower, placeholder for result
        jason['data']['data01'][1] = [red_lower, 0.25, amber_lower, 0] #red_lower, y2, amber_lower, placeholder for result. May need to change y2 as appropriate, or tie it to max y value + constant

    with open("New_SFvCSP_Distribution.py","w") as fo:
        fo.write("import json\n\n")
        fo.write("sfvcsp_graph = json.loads(\'"+json.dumps(jason)+"\')")

os.remove('SFvCSP_SingleGraph.json')
