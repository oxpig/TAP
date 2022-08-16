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

def plot_overlapping_hists(ther_cdrhasa,ther_weights,red_upper,amber_upper):
	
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
    plt.xlim(-0.2,6)
    ax.axvline(amber_upper,c='orange',linestyle='dashed')    #upper amber flag
    ax.axvline(red_upper,c='red',linestyle='dashed')   #upper red flag
    ax.axvline(2,c='black')   #A placeholder for the "currently tested antibody" line     NB: all above values will need correction
    mpld3.save_json(fig,'PNC_SingleGraph.json')
    mpld3.save_html(fig, 'PNC_SingleGraph.html')
#####################################	

if __name__ == '__main__':

    acceptable_answers = ['0','1','2','3','4']	

	#Load in the therapeutic data and generate the appropriate arrays
    with open('TAP_ABL_June22.json','r') as fi:
        data_ther = json.load(fi)
        PNC_data = {}
        for ab in data_ther:
            PNC_data[ab] = data_ther[ab]['PNC']

        red_upper = np.percentile([PNC_data[x] for x in PNC_data],100)
        amber_upper = np.percentile([PNC_data[x] for x in PNC_data],95)

        therapeutic_array, therapeutic_weights = generate_normalised_arrays(PNC_data)

	#Load in the NGS data and generate the appropriate arrays
        #with open('./Jaro_Patch_Negative_CDR.pkl','rb') as fi:
	#	data_jaro_ngs = pickle.load(fi)
	#	jaro_ngs_array, jaro_ngs_weights = generate_normalised_arrays(data_jaro_ngs)

	#Plot the overlapping histogram
    plot_overlapping_hists(therapeutic_array,therapeutic_weights,red_upper,amber_upper)
    with open("PNC_SingleGraph.json","r") as fi:
        jason = json.load(fi)
        jason['height'] = 400.0
        jason['width'] = 400.0
        for i in range(len(jason['axes'][0]['lines'])):
            jason['axes'][0]['lines'][i]['linewidth'] = 3
            jason['axes'][0]['lines'][i]['coordinates'] = 'data'
        jason['data']['data01'][0] = [amber_upper, 0, red_upper, 2] #amber upper, y1, red upper, placeholder for result
        jason['data']['data01'][1] = [amber_upper, 0.55, red_upper, 2] #amber_upper, y2, red_upper, placeholder for result. May need to change y2 as appropriate, or tie it to max y value + constant

        with open("New_PNC_Distribution.py","w") as fo:
            fo.write("import json\n\n")
            fo.write("pnc_graph = json.loads(\'"+json.dumps(jason)+"\')")

os.remove('PNC_SingleGraph.json')
