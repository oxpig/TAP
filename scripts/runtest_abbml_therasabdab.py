import os
import sys
import json
import time
import subprocess
import pandas as pd

csv_file = sys.argv[1]
workdir = sys.argv[2]

df = pd.read_csv(csv_file)
sequence_pairs = df[['heavy_chain_seq', 'light_chain_seq']].values
model_ids_list = df['therapeautic'].values

logfile_name = os.path.basename(workdir.rstrip('/'))+'.log'
logfile_path = os.path.join(workdir, logfile_name)
log = open(logfile_path,'w')

ABodyBuilder="/data/dragon000/sanjuan/research/ABodyBuilder/bin/ABodyBuilder"

for i in range(len(sequence_pairs[:2])):
    outdir = workdir+'/'+model_ids_list[i]
    subprocess.run(['mkdir',outdir])

    log.write("Starting modelling: "+model_ids_list[i]+"\n")
    tic = time.perf_counter()

    H_sequence, L_sequence = list(sequence_pairs[i])
    ###########################################################
    cmd = [ABodyBuilder,
           "--verbose",
           "--light", L_sequence,
           "--heavy", H_sequence,
           "--refine", str(1),
           "--id_threshold","1.000",
           "--path", outdir
          ]

    proc = subprocess.Popen(cmd,
                            stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT
                           )

    for line in proc.stdout:
        log.write(line.decode('utf-8'))
    proc.wait()

    log.write("Ending modelling: "+model_ids_list[i]+"\n")
    ###########################################################
    toc = time.perf_counter()
    log.write("Processing time: "+ str(toc-tic)+"\n\n")

log.close()
