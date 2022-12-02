"""
A script to produce overlapping bar charts of therapeutic,
NGS Unique by CDR and NGS Unique by chain data for each
CDR loop.
"""

import json
import matplotlib
matplotlib.use('agg')
import matplotlib.pyplot as plt
import numpy as np
import mpld3
import os

matplotlib.rc('xtick',labelsize=15)
matplotlib.rc('ytick',labelsize=15)

with open("TAP_ABL_June22.json","rb") as fi:
	therapeuticdata = json.load(fi)

#Arrays Initialised
total_CST_array = []

#Arrays Populateds
for antibody in therapeuticdata:
	total_CST_array.append(therapeuticdata[antibody]['Tot_CDR_Len'])

################################################################################################
#Total CDR Loop Length Plot for Therapeutics

N = max(total_CST_array)

red_lower = np.percentile(total_CST_array,0)
amber_lower = np.percentile(total_CST_array,5)
amber_upper = np.percentile(total_CST_array,95)
red_upper = np.percentile(total_CST_array,100)

y = np.zeros(N-26)
y_percent = np.zeros(N-26)
x = range(35, N+9)
for i in range(0,N-26):
	y[i] = total_CST_array.count(i+35)

scaling_factor_CST_all = sum(y)

for j in range(0,len(y)):
	y_percent[j] = float(y[j])/float(scaling_factor_CST_all)

width = 1.0

fig, ax = plt.subplots()
ax.bar(x, y_percent,width,color='blue',alpha=0.60,edgecolor='black',linewidth=1.0,align='center',label='CST Models')

ax.axvline(red_lower,c='red',linestyle='dashed')
ax.axvline(amber_lower,c='orange',linestyle='dashed')
ax.axvline(amber_upper,c='orange',linestyle='dashed')    #upper amber flag
ax.axvline(red_upper,c='red',linestyle='dashed')   #upper red flag
ax.axvline(45,c='black')   #A placeholder for the "currently tested antibody" line     NB: all above values will need correction
mpld3.save_json(fig,'CDR_Len_Distribution.json')
mydict = mpld3.fig_to_dict(fig)
print(mydict)
mpld3.save_html(fig, 'CDR_Len_Distribution.html')
################################################################################################
#Reset some parameters and save as python file
with open("CDR_Len_Distribution.json","r") as fi:
    jason = json.load(fi)
    jason['height'] = 400.0
    jason['width'] = 400.0
    for i in range(len(jason['axes'][0]['lines'])):
        jason['axes'][0]['lines'][i]['linewidth'] = 3
        jason['axes'][0]['lines'][i]['coordinates'] = 'data'
    jason['data']['data01'][0] = [red_lower, 0, amber_lower, amber_upper, red_upper, 45] #red lower, y1, amber lower, amber upper, red upper, placeholder for result
    jason['data']['data01'][1] = [red_lower, 0.11, amber_lower, amber_upper, red_upper, 45] #red_lower, y2, amber_lower, amber_upper, red_upper, placeholder for result, May need to change y2 as appropriate or tie it to max(y_percent) + constant

with open("New_CDR_Len_Distribution.py","w") as fo:
    fo.write("import json\n\n")
    fo.write("cdr_graph = json.loads(\'"+json.dumps(jason)+"\')")
   
os.remove('CDR_Len_Distribution.json')
