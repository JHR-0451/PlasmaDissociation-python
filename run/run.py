#########################################################################################
#
#   Python Run script for the submission of dissociation after electron impact
#   Written by R Brook                                                 26.07.23
#   Modified by J Reid (To include Calder support)                     23.10.26
#   Inspired heavily by Oliver Bramley's run script for MCE/CCS
# 
#   Written to make submission of jobs to the HPC easier and quicker
#     
#
#########################################################################################
import sys
import socket
import os
import subprocess
import getpass
import shutil
import json

#########################################################################################
#                * NO NEED TO SCROLL FURTHER IF USING AS BLACKBOX *                     #
#########################################################################################


if __name__=="__main__":
    with open('inputs.json') as f:
        inputs=json.load(f)

    # Validate NIST selection before creating folders or submitting any jobs.
    if inputs["Molecule_data"]["Geom_flg"] == "NIST":
        from pathlib import Path
        code_dir = Path(__file__).resolve().parents[1] / "code"
        sys.path.insert(0, str(code_dir))
        from nist_geometry import validate_nist_request
        validate_nist_request(
            inputs["Molecule_data"].get("NIST_CAS", ""),
            inputs["Molecule_data"].get("NIST_charge", 0),
        )

    #Check basic arguements
    if(isinstance(inputs["HPC"]["repeats"],int)==False):
        sys.exit("Number of repeats must be an integer")
    elif(isinstance(inputs["HPC"]["cores"],int)==False):
        sys.exit("Number of parallel cores must be an integer")
    elif(inputs["HPC"]["repeats"]<1):
        sys.exit("Not enough runs selected. Must be 1 or greater")
    elif(inputs["HPC"]["cores"]>16):
        sys.exit("Too many cores selected. Maximum of 8 available")
    elif(inputs["HPC"]["cores"]<1):
        sys.exit("Not enough cores selected. Must be 1 or greater")

 
    print("Arguments checked")
    # Print a notice if a newer release exists (update.py); never stops the submission.
    try:
        subprocess.call([sys.executable, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                                      "update.py"), "--notice"], timeout=10)
    except Exception:
        pass
    # Get the hostname
    hostname = socket.gethostname()

    # Initialize HPCFLG
    HPCFLG = 0

    # Check for specific substrings in the hostname
    if "arc4" in hostname:
        HPCFLG = "arc"
    elif "arc3" in hostname:
        HPCFLG = "arc"
    elif "aire" in hostname:
        HPCFLG = "aire"
    elif "calder" in hostname:
        HPCFLG = "calder"

    print(f"HPCFLG: {HPCFLG}")

    if(HPCFLG==0):
        EXDIR="../EXEC"
        if not os.path.exists("../EXEC"):
            os.mkdir("../EXEC")  
    elif(HPCFLG=="arc"):
        EXDIR="/nobackup/"+getpass.getuser()
        HOME_DIR = os.getcwd()
        if not os.path.exists(EXDIR):
            os.mkdir(EXDIR)
    elif(HPCFLG=="aire"):
        EXDIR="/mnt/scratch/"+getpass.getuser()
        if not os.path.exists(EXDIR):
            os.mkdir(EXDIR)
    elif HPCFLG == "calder":
        EXDIR = "/scratch-calder/users/"+ getpass.getuser()
        if not os.path.isdir(EXDIR):
            raise RuntimeError(f"Calder scratch directory unavailable: {EXDIR}")
    
    if os.path.exists(EXDIR+"/"+inputs["HPC"]["Runfolder"]):
        value=input("File already exists do you want to delete it? y/n\n")
        if(value=='y'):
            shutil.rmtree(EXDIR+"/"+inputs["HPC"]["Runfolder"])
        else:
            sys.exit("Runfolder already exists. Change the Runfolder name or delte/move it")
    
    os.mkdir(EXDIR+"/"+inputs["HPC"]["Runfolder"])
    EXDIR1=EXDIR+"/"+inputs["HPC"]["Runfolder"]  
    os.mkdir(EXDIR1+"/results")
    os.mkdir(EXDIR1+"/repetitions")
    os.mkdir(EXDIR1+"/results/bonds")
    with open(EXDIR1+"/results/bonds/allbonds.out", 'w'):
        pass
    os.mkdir(EXDIR1+"/results/specifics")
    os.mkdir(EXDIR1+"/results/graphs")
    os.mkdir(EXDIR1+"/setup")
    if (inputs["Molecule_data"]["Geom_flg"]) == "Initial":
        shutil.copy2("../Initial_Geometry/"+inputs["Molecule_data"]["Molecule"]+".txt",EXDIR1+"/setup/initial_guess.txt")
    os.mkdir(EXDIR1+"/setup/tmp")
    shutil.copy2("restart.py",EXDIR1)
    shutil.copy2("inputs.json",EXDIR1)
    # Record the code version used (commit, release tag, any local edits); never stops the submission.
    try:
        repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        def git(*args):
            return subprocess.run(["git", "-C", repo] + list(args), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                  universal_newlines=True, timeout=30).stdout.strip()
        with open(EXDIR1+"/code_version.txt", "w") as f:
            f.write("Version: "+git("describe", "--tags", "--always")+"\n")
            f.write("Commit:  "+git("log", "-1", "--format=%H %ad %s", "--date=iso")+"\n")
            f.write("Branch:  "+git("rev-parse", "--abbrev-ref", "HEAD")+"\n")
            f.write("Folder:  "+repo+"\n")
            f.write("Local changes: "+(git("status", "--short") or "none")+"\n")
            f.write(git("diff", "HEAD")+"\n")
    except Exception as err:
        print("Code version not saved:", err)

    for i in range(inputs["HPC"]["repeats"]):
        os.mkdir(EXDIR1+"/repetitions/rep-"+str(i+1))
        os.mkdir(EXDIR1+"/repetitions/rep-"+str(i+1)+"/output")
        os.mkdir(EXDIR1+"/repetitions/rep-"+str(i+1)+"/tmp")
        os.mkdir(EXDIR1+"/repetitions/rep-"+str(i+1)+"/checks")
        if(inputs["Molecule_data"]["Geom_flg"] == "Full"):
            shutil.copy2("../"+inputs["Molecule_data"]["Molecule"]+"/Geom/Geometry."+str(i+inputs["Molecule_data"]["Geom_file_start"]),EXDIR1+"/repetitions/rep-"+str(i+1)+"/Geometry")
    
    if HPCFLG==1:
            shutil.copytree("../code", EXDIR1+'/code')
    if(inputs["Molecule_data"]["Geom_flg"] =="Full"):
        shutil.copy2("../"+inputs["Molecule_data"]["Molecule"]+"/bondarr.txt",EXDIR1+"/results")
    
    os.chdir(EXDIR1)
    EXDIR1=os.getcwd()
    if HPCFLG == "arc":
        # Makes Job Submission sctipt for initial setup
        if inputs["Molecule_data"]["Geom_flg"] in ["PubChem", "NIST", "Initial"]:
            file2="Setup_"+inputs["HPC"]["Runfolder"]+".sh"
            f=open(file2,"w")
            f.write("#$ -cwd -V \n")
            f.write("#$ -l h_vmem=4G,h_rt=02:00:00 \n")
            f.write("#$ -N Setup_"+inputs["HPC"]["Runfolder"]+" \n")
            f.write("#$ -pe smp "+str(inputs["HPC"]["cores"])+" \n") #Use shared memory parallel environemnt 
            if(inputs["Elec_structure"]["method"]=="QChem"):
                f.write("module load  test qchem \n")
                f.write("mkdir $TMPDIR/qchemlocal\n")
                f.write("tar -xzvf /nobackup/"+getpass.getuser()+"/qchem.tar.gz -C $TMPDIR/qchemlocal\n")
                f.write('qchemlocal=$TMPDIR/qchemlocal\n')
                f.write('export QCHEM_HOME="$qchemlocal"\n')
                f.write('export QC="$qchemlocal"\n')
                f.write('export QCAUX="$QC/qcaux"\n')
                f.write('export QCPROG="$QC/exe/qcprog.exe"\n')
                f.write('export QCPROG_S="$QC/exe/qcprog.exe_s"\n')
                f.write('export PATH="$PATH:$QC/exe:$QC/bin"\n')
                f.write("export QCSCRATCH="+EXDIR1+"/setup/tmp \n")
            f.write("cd "+EXDIR1+"/setup \n")
            f.write("python "+HOME_DIR+"/../code/setup.py")
            f.close()
            command = ['qsub','-N','Setup_'+inputs["HPC"]["Runfolder"], file2]
            subprocess.call(command)
        
        
        file1="Plasma_"+inputs["HPC"]["Runfolder"]+"_1.sh"
        f=open(file1,"w")
        f.write("#$ -cwd -V \n")
        f.write("#$ -l h_vmem=8G,h_rt="+str(inputs["HPC"]["hours"])+":00:00 \n")
        f.write("#$ -N Plasma_"+inputs["HPC"]["Runfolder"]+"_1 \n")
        f.write("#$ -pe smp "+str(inputs["HPC"]["cores"])+" \n") #Use shared memory parallel environemnt 
        f.write("#$ -t 1-"+str(inputs["HPC"]["repeats"])+" \n")
        if(inputs["Elec_structure"]["GPU"]==1):
            f.write('#$ -l coproc_p100=1 \n')
        if(inputs["Elec_structure"]["method"]=="QChem"):
            f.write("module load test qchem \n")
            f.write("module load qchem \n")
            f.write("mkdir $TMPDIR/qchemlocal\n")
            f.write("tar -xzvf /nobackup/"+getpass.getuser()+"/qchem.tar.gz -C $TMPDIR/qchemlocal\n")
            f.write('qchemlocal=$TMPDIR/qchemlocal\n')
            f.write('export QCHEM_HOME="$qchemlocal"\n')
            f.write('export QC="$qchemlocal"\n')
            f.write('export QCAUX="$QC/qcaux"\n')
            f.write('export QCPROG="$QC/exe/qcprog.exe"\n')
            f.write('export QCPROG_S="$QC/exe/qcprog.exe_s"\n')
            f.write('export PATH="$PATH:$QC/exe:$QC/bin"\n')
            f.write("export QCSCRATCH="+EXDIR1+"/repetitions/rep-$SGE_TASK_ID \n")
        f.write("unset GOMP_CPU_AFFINITY KMP_AFFINITY \n")    
        f.write("cd "+EXDIR1+"/repetitions/rep-$SGE_TASK_ID \n")
        f.write("python "+HOME_DIR+"/../code/main.py")
        f.close()
        command = ['qsub','-N','Plasma_'+inputs["HPC"]["Runfolder"]+'_1', '-hold_jid', 'Setup_'+inputs["HPC"]["Runfolder"], file1]
        subprocess.call(command)

        for i in range(inputs["HPC"]["initre"]):
            file1="Plasma_"+inputs["HPC"]["Runfolder"]+"_"+str(i+2)+".sh"
            f=open(file1,"w")
            f.write("#$ -cwd -V \n")
            f.write("#$ -l h_vmem=2G,h_rt=48:00:00 \n")
            f.write("#$ -N Plasma_"+inputs["HPC"]["Runfolder"]+"_"+str(i+2)+" \n")
            f.write("#$ -pe smp "+str(inputs["HPC"]["cores"])+" \n") #Use shared memory parallel environemnt 
            f.write("#$ -t 1-"+str(inputs["HPC"]["repeats"])+" \n")
            f.write("module load qchem \n")
            f.write("mkdir $TMPDIR/qchemlocal\n")
            if(inputs["Elec_structure"]["method"]=="QChem"):
                f.write("mkdir $TMPDIR/qchemlocal\n")
                f.write("tar -xzvf /nobackup/"+getpass.getuser()+"/qchem.tar.gz -C $TMPDIR/qchemlocal\n")
                f.write('qchemlocal=$TMPDIR/qchemlocal\n')
                f.write('export QCHEM_HOME="$qchemlocal"\n')
                f.write('export QC="$qchemlocal"\n')
                f.write('export QCAUX="$QC/qcaux"\n')
                f.write('export QCPROG="$QC/exe/qcprog.exe"\n')
                f.write('export QCPROG_S="$QC/exe/qcprog.exe_s"\n')
                f.write('export PATH="$PATH:$QC/exe:$QC/bin"\n')
                f.write("export QCSCRATCH="+EXDIR1+"/setup/tmp \n")
            f.write("cd "+EXDIR1+"/repetitions/rep-$SGE_TASK_ID \n")
            f.write("./../main")
            f.close()
            command = ['qsub','-N','Plasma_'+inputs["HPC"]["Runfolder"]+'_'+str(i+2), '-hold_jid', 'Plasma_'+inputs["HPC"]["Runfolder"]+'_'+str(i+1), file1]
            subprocess.call(command)
    elif HPCFLG in ( "aire", "calder"):
    # AIRE job submission script
        # Memory per job in GB (optional inputs; the defaults are the previous fixed values)
        setup_mem_gb = int(inputs["HPC"].get("setup_mem_gb", 8))
        mem_gb = int(inputs["HPC"].get("mem_gb", 4))
        if inputs["Molecule_data"]["Geom_flg"] in ["PubChem", "NIST", "Initial"]:
            file2 = "Setup_" + inputs["HPC"]["Runfolder"] + ".sh"
            with open(file2, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("#SBATCH --job-name=Setup_" + inputs["HPC"]["Runfolder"] + "\n")
                f.write("#SBATCH --time=02:00:00\n")
                f.write("#SBATCH --mem="+str(setup_mem_gb)+"G\n")
                f.write("#SBATCH --cpus-per-task=" + str(inputs["HPC"]["cores"]) + "\n")
                if inputs["Elec_structure"]["method"] == "QChem":
                    f.write("export LM_LICENSE_FILE=27000@uol-lnx-lic01.leeds.ac.uk\n")
                    if HPCFLG == "calder":
                        # R5: Calder compute nodes list an unresponsive first nameserver; each DNS lookup in the
                        # FlexLM licence checkout waited 5 s (~30 s per Q-Chem call). Results unchanged (tested).
                        f.write('export RES_OPTIONS="rotate timeout:1 attempts:1"\n')
                        f.write('set -e\n')
                        f.write('qchemlocal=$(mktemp -d "${TMPDIR:-/tmp}/qchem-${SLURM_JOB_ID}-XXXXXX")\n')
                        f.write('trap \'rm -rf -- "$qchemlocal"\' EXIT\n')
                        f.write('tar -xzf /users/' + getpass.getuser() + '/qchem.tar.gz -C "$qchemlocal"\n')
                    else:
                        f.write("mkdir $TMPDIR/qchemlocal\n")
                        f.write("tar -xzvf /users/" + getpass.getuser() + "/qchem.tar.gz -C $TMPDIR/qchemlocal\n")
                        f.write('qchemlocal=$TMPDIR/qchemlocal\n')
                    f.write('export QCHEM_HOME="$qchemlocal"\n')
                    f.write('export QC="$qchemlocal"\n')
                    f.write('export QCAUX="$QC/qcaux"\n')
                    f.write('export QCPROG="$QC/exe/qcprog.exe"\n')
                    f.write('export QCPROG_S="$QC/exe/qcprog.exe_s"\n')
                    f.write('export PATH="$PATH:$QC/exe:$QC/bin"\n')
                    f.write("export QCSCRATCH=" + EXDIR1 + "/setup/tmp \n")
                f.write("export PYTHONUNBUFFERED=1\n")     # R6
                f.write("cd " + EXDIR1 + "/setup \n")
                f.write("python "+os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+"/code/setup.py")
            setup_command = ['sbatch', '--parsable', file2]
            setup_job_id = subprocess.check_output(setup_command).strip().decode('utf-8')
            print(setup_job_id)

        file1="Plasma_"+inputs["HPC"]["Runfolder"]+"_1.sh"
        f=open(file1,"w")
        f.write("#!/bin/bash\n")
        f.write("#SBATCH --job-name=Plasma_"+inputs["HPC"]["Runfolder"]+"_1 \n")
        f.write("#SBATCH --mem="+str(mem_gb)+"G\n")
        f.write("#SBATCH --time="+str(inputs["HPC"]["hours"])+":00:00\n")
        f.write("#SBATCH --cpus-per-task="+str(inputs["HPC"]["cores"])+" \n")
        f.write("#SBATCH --array=1-"+str(inputs["HPC"]["repeats"])+"%100  \n")
        if(inputs["Elec_structure"]["method"]=="QChem"):
            f.write("export LM_LICENSE_FILE=27000@uol-lnx-lic01.leeds.ac.uk\n")
            if HPCFLG == "calder":
                f.write('export RES_OPTIONS="rotate timeout:1 attempts:1"\n')   # R5: see Setup script above
                f.write('set -e\n')
                f.write('qchemlocal=$(mktemp -d "${TMPDIR:-/tmp}/qchem-${SLURM_JOB_ID}-XXXXXX")\n')
                f.write('trap \'rm -rf -- "$qchemlocal"\' EXIT\n')
                f.write('tar -xzf /users/' + getpass.getuser() + '/qchem.tar.gz -C "$qchemlocal"\n')
            else:
                f.write("mkdir $TMPDIR/qchemlocal\n")
                f.write("tar -xzvf /users/" + getpass.getuser() + "/qchem.tar.gz -C $TMPDIR/qchemlocal\n")
                f.write('qchemlocal=$TMPDIR/qchemlocal\n')
            f.write('export QCHEM_HOME="$qchemlocal"\n')
            f.write('export QC="$qchemlocal"\n')
            f.write('export QCAUX="$QC/qcaux"\n')
            f.write('export QCPROG="$QC/exe/qcprog.exe"\n')
            f.write('export QCPROG_S="$QC/exe/qcprog.exe_s"\n')
            f.write('export PATH="$PATH:$QC/exe:$QC/bin"\n')
            f.write("export QCSCRATCH="+EXDIR1+"/repetitions/rep-$SLURM_ARRAY_TASK_ID \n")  
        f.write("export PYTHONUNBUFFERED=1\n")             # R6: print output reaches the Slurm log even if the job is stopped
        f.write("cd "+EXDIR1+"/repetitions/rep-$SLURM_ARRAY_TASK_ID \n")
        # R3: automatic resubmission after a walltime stop. main.py is stopped walltime_margin_min minutes before
        # the walltime (exit code 124 from timeout); this task alone is then resubmitted and resumes from the
        # checkpoint files (trajectory: xyz/momenta/forces.all + molecule.json + orbitals; GS prep:
        # gs_prep_checkpoint.pkl). At most max_attempts runs per rep (1 = no resubmission, original behaviour).
        # Not resubmitted: finished reps, reps with an ERROR file, and any exit other than the timeout.
        max_attempts = int(inputs["HPC"].get("max_attempts", 5))
        margin_min = int(inputs["HPC"].get("walltime_margin_min", 10))
        limit_s = int(inputs["HPC"]["hours"]) * 3600 - margin_min * 60
        if limit_s <= 0:
            sys.exit("HPC: walltime_margin_min must be shorter than hours")
        script_path = os.path.abspath(file1)
        main_py = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+"/code/main.py"
        f.write("ATT=$(( $(cat .attempt 2>/dev/null || echo 0) + 1 )); echo $ATT > .attempt\n")
        f.write('if [ $ATT -gt 1 ] && [ -f f.all ]; then mv f.all f.all.attempt$((ATT-1)); fi\n')
        f.write('echo "attempt $ATT of '+str(max_attempts)+' (job ${SLURM_JOB_ID}), started $(date)" >> attempts.log\n')
        f.write("rc=0; timeout -k 60 "+str(limit_s)+" python "+main_py+" || rc=$?\n")
        f.write('echo "attempt $ATT ended $(date), exit $rc" >> attempts.log\n')
        f.write("if [ -f output/dissociation.out ] && [ -f output/fragments.out ]; then exit 0; fi\n")
        f.write('if [ -f ERROR ]; then echo "ERROR file present: not resubmitted" >> attempts.log; exit 0; fi\n')
        f.write('if [ $rc -ne 124 ]; then echo "exit $rc without results: not resubmitted" >> attempts.log; exit $rc; fi\n')
        f.write('if [ $ATT -ge '+str(max_attempts)+' ]; then echo "max_attempts reached: not resubmitted" >> attempts.log; exit 1; fi\n')
        f.write("sbatch --array=$SLURM_ARRAY_TASK_ID "+script_path+" >> attempts.log\n")
        f.close()
        if inputs["Molecule_data"]["Geom_flg"] in ["PubChem", "NIST", "Initial"]:
            plasma_command = ['sbatch', '--dependency=afterok:' + setup_job_id, file1]
            subprocess.call(plasma_command)
        elif inputs["Molecule_data"]["Geom_flg"] in ["Full"]:
            plasma_command = ['sbatch', file1]
            subprocess.call(plasma_command)

    else: 
        for i in range(inputs["HPC"]["repeats"]):
            os.chdir(EXDIR1+"/rep-"+str(i+1))
            if inputs["Molecule_data"]["Geom_flg"] == 1:
                subprocess.call(["python", "../../../code/setup.py"])
            subprocess.call(["python", "../../../code/main.py"])

       
        
