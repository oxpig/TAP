import os
import sys
import json
import time
import subprocess
import pandas as pd
import torch
torch.set_num_threads(1) # Otherwise torch will use all CPUs available
import joblib

def call_ABodyBuilderML(model_id, HL_sequence):
    ABodyBuilder="/data/dragon000/sanjuan/research/ABodyBuilder/bin/ABodyBuilder"
    ###########################################################
    # set up
    outdir = os.path.join(workdir, model_id)
    subprocess.run(['mkdir',outdir])
    
    H_sequence, L_sequence = HL_sequence.split("/")
    ###########################################################
    # initiate logging
    logfile_name = os.path.basename(outdir.rstrip('/'))+'.log'
    logfile_path = os.path.join(outdir, logfile_name)
    log = open(logfile_path,'w')    
    ###########################################################
    log.write("Starting modelling: "+model_id+"\n")
    tic = time.perf_counter()
    
    # execute modelling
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
    ###########################################################
    # logging modelling verbose output
    for line in proc.stdout:
        log.write(line.decode('utf-8'))
    proc.wait()
    log.write("Ending modelling: "+model_id+"\n")
    toc = time.perf_counter()
    log.write("Processing time: "+ str(toc-tic)+"\n\n")
    log.close()
    
    
csv_file = sys.argv[1]
workdir  = sys.argv[2]
n_cpus   = int(sys.argv[3])

df = pd.read_csv(csv_file)
columns = ['therapeautic', 'HL_sequence']
parameters = list(map(list, df[columns].values))

f = call_ABodyBuilderML
N_models = len(parameters)
joblib.Parallel(n_jobs=n_cpus)(joblib.delayed(f)(*parameters[i]) for i in range(N_models))
