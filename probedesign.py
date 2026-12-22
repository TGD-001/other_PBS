import pandas as pd
import argparse
from Bio.Seq import Seq
from Bio.Blast.Applications import NcbiblastnCommandline as bn
import io
import numpy as np
from datetime import date

def parse_args():
    description = "input gene name"
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--gene", type=str,
                        default='eGFP',
                        help="input gene name")
    return vars(parser.parse_args())



def start():

    # These are required inputs
    name        = str(input("What is the gene name? (ex. eGFP) "))
    fullseq     = str(input("Enter the sense sequence of your cDNA without spaces or returns. "))
    fullseq = fullseq.upper()
    amplifier   = str(input("What is the amplifier to be used with this probe set? B1,B2,B3,B4,B5,B7,B9,B10,B11,B13,B14,B15,or B17  ").upper())
    if amplifier not in ['B1','B2','B3','B4','B5','B7','B9','B10','B11','B13','B14','B15','B17']:
        print("That choice was not recognized. Try again. ")
        amplifier   = str(input("What is the amplifier to be used with this probe set? B1,B2,B3,B4,B5,B7,B9,B10,B11,B13,B14,B15,or B17  ").upper())

    pause       = int(input("How many bases from 5' end of the Sense RNA before starting to hybridize? ex. 100 "))
    polyAT      = int(input("What is the max acceptable length for polyA or polyT homopolymers? "))
    polyCG      = int(input("What is the max acceptable length for polyC or polyG homopolymers? "))


    if (input("Do you want to choose program options?  Y -or- N ")).upper() == 'Y':

        # These are optional inputs
        choose1      = (str(input("Do you want to be able to select between potential longest probe sets? (Choosing 'n' defaults to the first longest set of probes.) Y or N   "))).lower()
        BlastProbes = (str(input("Would you like to BLAST potential probes against a FASTA file?  Y or N   "))).lower()
        #BlastcDNA   = (str(input("Would you like BLAST the input cDNA against a FASTA file for comparison with the BLAST of probes?  Y or N   "))).lower()
        if (BlastProbes).lower() == 'y':
            db          = str(input("Where is the FASTA file you would like to BLAST against? Example: 'C:/users/user/***.fasta' " ))
            show        = (str(input("Do you want to display detailed BLAST outputs? Y or N   "))).lower()
            dropout     = (str(input("Do you want to eliminate probes that appear in low quaility BLAST outputs? Y or N   "))).lower()
        else:
            db = "n"
            show= "n"
            dropout = "n"
        report      = (str(input("Do you want to display chosen parameters in output? Y or N   "))).lower()
        maxprobe    = (str(input("Do you want to limit the number of probes made?  Y or N    "))).lower()
        if maxprobe == 'y':
            numbr   = int(input("Enter a particular number of probes made. The default max is 33.  Enter integer -or- leave empty for default 33 pairs.  ") or "0")    
        else:
            numbr = 0
    else:
        choose1='n'
        BlastProbes='n' 
        #BlastcDNA='n'
        db="n"
        dropout='n'
        show='n'
        report='n'
        maxprobe='n'
        numbr = int(0)

    return(name,fullseq,amplifier,pause,choose1,polyAT,polyCG,BlastProbes,db,dropout,show,report,maxprobe,numbr)


def maker(name,fullseq,amplifier,pause,choose,polyAT,polyCG,BlastProbes,db,dropout,show,report,maxprobe,numbr): 
    
    pd.set_option('display.max_columns', 500)
    pd.set_option('display.max_rows',5000)
    pd.set_option('display.width', 80)
    
    BlastcDNA = 'n'
    all_output = []

    __author__ = "Ryan W Null - ORCID_0000-0002-3830-4152"
    __copyright__ = "Copyright 2019-2021  The Ozpolat Lab,  https://bduyguozpolat.org/ "
    __credits__ = ['M. Desmond Ramirez - ORCID_0000-0003-3873-6999','Dennis Sun - ORCID_0000-0003-1000-7276','B. Duygu Ozpolat - ORCID_0000-0002-1900-965X']
    __source__ = "https://github.com/rwnull/insitu_probe_generator"
    __license__ = "GPL 3.0"
    __version__ = "2021_0.3.2"
    __DOI__ = "https://doi.org/10.5281/zenodo.3871970"

    def amp(ampl): 
        if ampl == "B1":
            upspc= "aa"
            dnspc= "ta"
            up = "GAGGAGGGCAGCAAACGG"
            dn = "GAAGAGTCTTCCTTTACG"
        elif ampl == "B2":
            upspc= "aa"
            dnspc= "aa"
            up = "CCTCGTAAATCCTCATCA"
            dn = "ATCATCCAGTAAACCGCC"
        elif ampl == "B3":
            upspc= "tt"
            dnspc= "tt"
            up = "GTCCCTGCCTCTATATCT"
            dn = "CCACTCAACTTTAACCCG"
        elif ampl == "B4":
            upspc= "aa"
            dnspc= "at"
            up = "CCTCAACCTACCTCCAAC"
            dn = "TCTCACCATATTCGCTTC"
        elif ampl == "B5":
            upspc= "aa"
            dnspc= "aa"
            up = "CTCACTCCCAATCTCTAT"
            dn = "CTACCCTACAAATCCAAT"
        elif ampl == "B7":
            upspc= "ww"
            dnspc= "ww"
            up = "CTTCAACCTCCACCTACC"
            dn = "TCCAATCCCTACCCTCAC"
        elif ampl == "B9":
            upspc= "ww"
            dnspc= "ww"
            up = "CACGTATCTACTCCACTC"
            dn = "TCAGCACACTCCCAACCC"
        elif ampl == "B10":
            upspc= "ww"
            dnspc= "ww"
            up = "CCTCAAGATACTCCTCTA"
            dn = "CCTACTCGACTACCCTAG"
        elif ampl == "B11":
            upspc= "ww"
            dnspc= "ww"
            up = "CGCTTAGATATCACTCCT"
            dn = "ACGTCGACCACACTCATC"
        elif ampl == "B13":
            upspc= "ww"
            dnspc= "ww"
            up = "AGGTAACGCCTTCCTGCT"
            dn = "TTATGCTCAACATACAAC"
        elif ampl == "B14":
            upspc= "ww"
            dnspc= "ww"
            up = "AATGTCAATAGCGAGCGA"
            dn = "CCCTATATTTCTGCACAG"
        elif ampl == "B15":
            upspc= "ww"
            dnspc= "ww"
            up = "CAGATTAACACACCACAA"
            dn = "GGTATCTCGAACACTCTC"
        elif ampl == "B17":
            upspc= "ww"
            dnspc= "ww"
            up = "CGATTGTTTGTTGTGGAC"
            dn = "GCATGCTAATCGGATGAG"
        else:
            print ("Please try again")
        return([upspc,dnspc,up,dn])


    def max33(maxprobe,seqs,numbr):
        if maxprobe == 'y':
            if int(numbr) < int(len(seqs)):
                reduced = []
                entry = np.zeros(len(seqs))
                if numbr == 0:
                    keep = 33
                else:
                    keep = numbr             # this is the max number of probe pairs that ensures the cheapest opool at 50pmol
                skip = (len(seqs))-keep
                zeroesperones = int(skip/keep)
                addtnl0s = skip-(keep*zeroesperones)
                a = 0
                c = 0
                pos = 0
                while a < keep:
                    entry[pos] += 1
                    a += 1
                    pos += 1
                    if c < addtnl0s:
                        entry[pos] += 0
                        c += 1
                        pos += 1
                    b = 0
                    while b < zeroesperones:
                        entry[pos] += 0
                        pos += 1
                        b += 1
                a=0
                while a < addtnl0s-c:
                    entry[pos] += 0
                    pos += 1
                    a+=1            
                a = 0
                while a < len(seqs):
                    if entry[a] == 1:
                        reduced.append(seqs[a])
                        a+=1
                    else:
                        a+=1
                        pass     
                return(reduced)
        elif  int(numbr) >=  int(len(seqs)):
            print("There was were fewer than "+str(numbr)+" pairs, no action taken.")
            return(seqs)
        else:
            return(seqs)

        
    def output(cdna,g,fullseq,count,amplifier,name,pause,seqs,all_output):

        amplifier=str((amplifier).upper())
        test=amp(amplifier)
        uspc=test[0]
        dspc=test[1]
        upinit=test[2]
        dninit=test[3]
        
        if int(count) > 0:
            tab = " "
            all_output.append("\n")
            all_output.append("Figure Layout of Probe Sequences:")
            all_output.append("")
            all_output.append(str(amplifier+"_"+str(name)+"_PP"+str(count)+"_Dla"+str(pause)))
            all_output.append(''.join(["Pair# ","\t","Initiator ","\t","Spacer ","\t","Probe ","\t","Probe ","\t","Spacer ","\t","Initiator"]))
            i=0
            while i < len(seqs):
                all_output.append(''.join([str(i+1),"\t",tab,"\t",upinit,"\t",tab,"\t",uspc,"\t",tab,"\t",seqs[i][1][27:52],"\t",tab,"\t",tab,"\t",seqs[i][1][0:25],"\t",tab,"\t",dspc,"\t",tab,"\t",dninit]))
                i+=1
            all_output.append("\n")
            all_output.append("\n")
            all_output.append("Below are the hybridizing sequences and where they align to the cDNA:")
            all_output.append(''.join(["Pair# ","\t","cDNAcoord ","\t","Probe ","\t","cDNAcoord ","\t","cDNAcoord ","\t","Probe ","\t","cDNAcoord"]))
            #i=0
            i=len(seqs)-1
            while i >= 0:
                pair = i+1
                coord1 = cdna - int(seqs[i][0])
                coord2 = coord1 - 25
                coord3 = coord2 - 2
                coord4 = cdna - int(seqs[i][2])
                all_output.append(''.join([(str)(pair),"\t",(str)(tab),"\t",(str)(coord1),"\t",(str)(tab),"\t",(str)(seqs[i][1][0:25]),"\t",(str)(tab),"\t",(str)(coord2),"\t",(str)(tab),"\t",(str)(tab),"\t",(str)(coord3),"\t",(str)(tab),"\t",(str)(seqs[i][1][27:52]),"\t",(str)(tab),"\t",(str)(coord4)]))
                i-=1
            all_output.append("\n")
            all_output.append("\n")
            all_output.append("This is the in-place localization of the probe pairs along the full-length sense cDNA.")
            all_output.append(">"+name+" Sense Strand")
            all_output.append(str(g))
            all_output.append("\n")
            all_output.append("\n")
            all_output.append("Anti-sense sequence used to create probes:")
            all_output.append(">"+name+" Anti-Sense Strand")
            all_output.append(str(fullseq))    
        # return(all_output)


        
        
        

    #Printing out header
    all_output.append("\n")
    all_output.append("HCR3.0 Probe Maker Output version "+__version__)
    all_output.append(__DOI__)
    all_output.append("Written by "+__author__) 
    all_output.append(" with "+__credits__[0])
    all_output.append(__credits__[1])
    all_output.append(' and '+__credits__[2])
    all_output.append(__copyright__)
    all_output.append(" with licensing provided under "+__license__)
    all_output.append("For more information visit: ")
    all_output.append(" "+__source__)
    all_output.append("\n")
    all_output.append("\n")
    all_output.append((str)(date.today()))
    all_output.append("\n")


    name=str(name)
    

    fullseq = Seq(fullseq)
    fullseq = fullseq.reverse_complement()
    fullseq = str(fullseq)
    cdna = len(fullseq)
    pause = int(pause)    
    
    
    amplifier=str((amplifier).upper())
    test=amp(amplifier)
    uspc=test[0]
    dspc=test[1]
    upinit=test[2]
    dninit=test[3]

    

    hpA = "A"*(polyAT+1)
    hpT = "T"*(polyAT+1)
    hpC = "C"*(polyCG+1)
    hpG = "G"*(polyCG+1)

    position = cdna-pause
    start = np.arange(0,cdna-52,1)
    end = np.arange(52,cdna,1)
    table = np.vstack([start,end])

    cull = 'y'
    seqs={}
    pos=[]


    a=0
    if cull == "y":
        while a < (position-52):
            if ((str(fullseq[table[0][a]:table[1][a]])).find(hpA) + (str(fullseq[table[0][a]:table[1][a]])).find(hpT) + (str(fullseq[table[0][a]:table[1][a]])).find(hpC) + (str(fullseq[table[0][a]:table[1][a]])).find(hpG) > -4):
                a += 1
            else:
                pos.append([table[0][a],table[1][a]])
                a += 1
        ## Creating the first trace through the sequence looking for max number of probe sequences 
        
        a = 0
        newlist = []
        newlista = []
        newlista2 = []
        newlistb = []
        newlistb2 = []
        strt=pos[0][0]
        stp=pos[0][1]
        newlista2.append([cdna-strt,cdna-stp])
        newlista.append([strt,stp])
        while a < len(pos):    
            if pos[a][0] > (stp + 2):
                strt = pos[a][0]
                stp  = pos[a][1]
                newlista2.append([cdna-strt,cdna-stp])
                newlista.append([strt,stp])
                a+=1
            else :
                a+=1
        lists = {}
        listz = {}
        listz[0] = newlista2
        lists[0] = newlista
        
        if choose == 'y':
            ## creating a recursive search for a path that results in the greatest number of probe sequences given the cull
            b = 1
            for x in np.arange(1,len(pos),1):   
                c=0
                strt=pos[x][0]
                stp=pos[x][1]
                newlistb = []
                newlistb2 = []
                newlistb2.append([cdna-strt,cdna-stp])
                newlistb.append([strt,stp])
                while c < len(pos):
                    if pos[c][0] > (stp + 2):
                        strt = pos[c][0]
                        stp  = pos[c][1]
                        newlistb.append([strt,stp])
                        newlistb2.append([cdna-strt,cdna-stp])
                        c+=1
                    else :
                        c+=1
                if len(newlistb2) >= len(newlista2):
                    lists[b] = newlistb
                    listz[b] = newlistb2
                    b+=1
                else:
                    b+=1


            all_output.append("The numbered groups below are your choices for probe sets.")
            all_output.append("  The numbers in the columns represent the probe start and stop positions along the parent cDNA.")
            all_output.append((pd.DataFrame(listz)))    ## Returns a comprehensive matrix for all of the longest possibilities, If user wants to define the probeset to use, this can be prompted to show
            all_output.append("\n")
            
            choice = int(input('Enter the number of the probe group with which you wish to proceed. '))
            newlist = np.array(lists[choice])
        else:
            choice = "Default"
            newlist = np.array(lists[0])
    
              
        graphic = ['n']*cdna
        
        count = str(len(newlist))
        
        
        
        pd.set_option('display.width', 1000) 
        
        if BlastProbes == 'n':
            newlist = max33(maxprobe,newlist,numbr)
            count = str(len(newlist))
            all_output.append("From the given parameters, we were able to make "+count+" probe pairs.")
            all_output.append("\n")
            all_output.append("Below is in IDT oPool submission_format.")
            all_output.append("Copy and Paste the lines below into an XLSX file for submission to IDT starting from 'Pool name'.")
            all_output.append("Pool name, Sequence")
            a=0
            while a < len(newlist):
                seqs[a] = [newlist[a][0],str(fullseq[newlist[a][0]:(newlist[a][0]+25)]+"nn"+fullseq[(newlist[a][0]+27):newlist[a][1]]),newlist[a][1]]
                graphic[newlist[a][0]:newlist[a][1]] = str(fullseq[newlist[a][0]:(newlist[a][0]+25)]+"nn"+fullseq[(newlist[a][0]+27):newlist[a][1]])
                all_output.append(str(amplifier+'_'+name+'_'+count+'_Dla'+str(pause)+','+upinit+uspc+str(seqs[a][1][27:52])))
                all_output.append(str(amplifier+'_'+name+'_'+count+'_Dla'+str(pause)+','+str(seqs[a][1][0:25])+dspc+dninit))
                a+=1
            g = ''
            g = g.join(graphic)
            g = Seq(g)
            g = g.reverse_complement()
        else:
            graphic = ['n']*cdna

    ## THE FOLLOWING SECTION CREATES A FASTA FILE FROM THE POTENTIAL PROBE SEQUENCES (BOTH 25BP PROBES COUPLED AS A SINGLE 52BP SEQUENCE INCLUDING A 2BP "nn" SPACER)        
        ## THE RESULTANT FASTA FILE IS BLASTED AGAINST THE USER SPECIFIED TRANSCRIPTOME FASTA 
        ## PROBES THAT MATCH A SEQUENCE IN BLAST WITH A LENGTH MATCH, 60BP > X > 40BP, AND AN E-VALUE < 1E-15 ARE KEPT, OTHERS ARE DISCARDED
    
    
        if BlastProbes == "y":
            all_output.append("\n")
            all_output.append("BLASTn of probes in progress, this may take a few minutes.")
            all_output.append("\n")
            seqs={} 
            remove = pd.DataFrame(columns = ["pos1","seq","pos2","fasta","num"])
            a=0
            tmpFA = open((str(name)+"PrelimProbes.fa"), "w")
            while a < len(newlist):
                nm = str('>'+str(a))
                seqs[a] = [newlist[a][0],str(fullseq[newlist[a][0]:(newlist[a][0]+25)]+"nn"+fullseq[(newlist[a][0]+27):newlist[a][1]]),newlist[a][1],nm,a]
                remove = remove.append({'pos1' : newlist[a][0], 'seq' : str(fullseq[newlist[a][0]:(newlist[a][0]+25)]+"nn"+fullseq[(newlist[a][0]+27):newlist[a][1]]), 'pos2' : newlist[a][1], 'fasta':nm, 'num':a},  
                ignore_index = True) 
                tmpFA.write(nm)
                tmpFA.write('\n')
                tmpFA.write(seqs[a][1])
                tmpFA.write('\n')
                a+=1
            tmpFA.close()
            
            
            
            
        ## Probe BLAST setup and execution from FASTA file prepared in previous step

            cline = bn(query = str(name)+"PrelimProbes.fa", subject = db, outfmt = 6, task = 'blastn-short') #this uses biopython's blastn formatting function and creates a commandline compatible command 
            stdout, stderr = cline() #cline() calls the string as a command and passes it to the command line, outputting the blast results to one variable and errors to the other

            ## From results of blast creating a numpy array (and Pandas database)
            dt = [(np.unicode_,8),(np.unicode_,40),(np.int32),(np.int32),(np.int32),(np.int32),(np.int32),(np.int32),(np.int32),(np.int32),(np.float),(np.float)]
            blastresult = (np.genfromtxt(io.StringIO(stdout),delimiter = '\t',dtype = dt))# "qseqid,sseqid,pident,length,mismatch,gapopen,qstart,qend,sstart,send,evalue,bitscore")
           


            ## This loop takes the data from the blast result and filters out probe pairs that do not meet criteria
                ## by setting a length match requirement this eliminates off-target pairs and half-pairs
                ## the e-value threshold ensures that the probe is a good match to the target

            i=0
            filterblast = []
            filterblastbad = []
            uniques = []
            uniquesbad = []
            while i < len(blastresult):
                if (blastresult[i][11]>=75.0 and blastresult[i][10]<=float(1e-13)):  #abs(blastresult[i][9]-blastresult[i][8])>40 and abs(blastresult[i][9]-blastresult[i][8])<=60
                    filterblast.append(blastresult[i])
                    uniques.append((blastresult[i][0])) #str
                    i+=1
                elif (blastresult[i][11]>=60.0 and blastresult[i][10]>float(1e-12)):
                    filterblastbad.append(blastresult[i])
                    uniquesbad.append((blastresult[i][0])) #str
                    i+=1
                else:
                    i+=1
            

        
            if len(filterblast) != 0:
                filterblast = np.array(filterblast)
                uniques = np.unique((uniques))     ##
                count = str((len(uniques)))
                filterblastbad = np.array(filterblastbad)
                uniquesbad = np.unique((uniquesbad)) 
                if len(uniquesbad) > 0:
                    if dropout == 'y':
                        ind = 0
                        for a in uniquesbad:
                            remove = remove.drop(remove.index[int(a)-ind])
                            ind += 1
                        remove = remove.reset_index()

                all_output.append("\n")      
                all_output.append("Probe pairs that had possible off-target matches to the provided database (lower e-value but with high site coverage). ")
                all_output.append("   Pairs ")
                all_output.append(uniquesbad)  
                all_output.append("Probe pairs that had good matches to the provided database were determined to be the following.")
                all_output.append("   Pairs ")
                all_output.append(uniques)
                all_output.append("\n")
                if show == 'y':
                    all_output.append("\n")
                    all_output.append("The list below shows potentially problematic binding between a probe and some sequence in the provided database.  ")
                    all_output.append("    Consider checking if the resulting subject ID is a cDNA you intend to amplify. ")
                    all_output.append("index qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue qcovs")
                    all_output.append(pd.DataFrame(filterblastbad))
                    all_output.append("\n")
                    all_output.append("\n")
                    all_output.append("\n")
                    all_output.append("This is a detailed look at the probes with good matches.")
                    all_output.append("\n")
                    all_output.append("index qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue qcovs")
                    all_output.append("\n")
                    all_output.append(pd.DataFrame(filterblast))
                    all_output.append("\n")

                if BlastcDNA == 'n':   
                    if len(uniquesbad) > 0:
                        if dropout == 'y':
                            remove = remove.to_dict()
                            a=0
                            seqs={}
                            while a <len(remove["pos1"]):
                                seqs[a] = (remove["pos1"][a],remove["seq"][a],remove["pos2"][a],remove["fasta"][a],remove["num"][a])
                                a += 1
                    
                    seqs = max33(maxprobe,seqs,numbr)
                    count = str(len(seqs))
                    all_output.append("\n")
                    all_output.append("\n")
                    all_output.append("\n")
                    all_output.append("The probes are provided below in IDT oPool submission format.")
                    all_output.append("Copy and Paste the lines below into an XLSX file for submission to IDT starting from 'Pool name'.")
                    all_output.append("\n")
                    all_output.append("Pool name, Sequence")
                    a=0
                    b=0
                    seqs1={}
                    while a < len(seqs):
                    #while a < len(uniques):
                        tmp = (seqs[a])
                        all_output.append(str(amplifier+'_'+name+'_'+count+'_Dla'+str(pause)+','+upinit+uspc+str(tmp[1][27:52])))
                        all_output.append(str(amplifier+'_'+name+'_'+count+'_Dla'+str(pause)+','+str(tmp[1][0:25])+dspc+dninit))
                        graphic[tmp[0]:tmp[2]] = str(tmp[1])
                        seqs1[b]=tmp
                        b+=1
                        a+=1
                    seqs=seqs1
                    
                    
                    g = ''
                    g = g.join(graphic) 
                    g = Seq(g)
                    g = g.reverse_complement()
            else:
                all_output.append("\n")
                all_output.append("Hmm.... There were no probes that fit the parameters specified within the FASTA file.   ")
                all_output.append("\n")
                all_output.append("  Try increasing the length of homopolymers tolerated, or BLAST against a different FASTA file.")
                all_output.append("  If BLASTing a heterologous sequence, i.e. GFP, this error could be because the RNA doesn't exist in your species. ")
                all_output.append("\n")
    
    output(cdna,g,fullseq,count,amplifier,name,pause,seqs,all_output)
    
    all_output.append("\n")
    if report == 'y':
        all_output.append("Run "+str(date.today())+"\n   with settings: \n\t5'Pause:\t"+str(pause)+" \n\tChoice of probe set:\t"+str((choose))+"\tPair used: "+str(choice)+" \n\tLength of acceptable polyA/polyT runs:\t"+str(polyAT)+" \n\tLength of acceptable polyC/polyG runs:\t"+str(polyCG)+" \n\tBLASTn of Probes:\t"+str((BlastProbes))+" \n\tRemoval of probes with low quality BLAST hits:\t"+str((dropout)) )

    all_output.append("\n")
    all_output.append("References: ")
    all_output.append(" See Choi et al. 2018 Development for HCR3.0 methodology details ")
    all_output.append(" https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6031405/ ")
    all_output.append(" See Wang et al. 2020 BioRxiv for expanded amplifier information ")
    all_output.append(' https://www.biorxiv.org/content/10.1101/274456v3 ')

    return all_output

    

if __name__ == '__main__': 
    args = parse_args()
    strt = start()
    name,fullseq,amplifier,pause,choose,polyAT,polyCG,BlastProbes,db,dropout,show,report,maxprobe,numbr = strt[0],strt[1],strt[2],strt[3],strt[4],strt[5],strt[6],strt[7],strt[8],strt[9],strt[10],strt[11],strt[12],strt[13]
    all_output = maker(name,fullseq,amplifier,pause,choose,polyAT,polyCG,BlastProbes,db,dropout,show,report,maxprobe,numbr)
    with open('./'+name+'_designresult',"w") as f:
        for line in all_output:
            # print(line)
            f.write(line+'\n')
