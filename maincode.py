from dicompylercore import dicomparser, dvh, dvhcalc
import numpy as np
import matplotlib.pyplot as plt
from pyradiobiology import * 
import csv
import pandas as pd
import os
from pathlib import Path

current_dir = Path.cwd()

os.path.join(current_dir.parents[0], "DataSetAll")

DATA_DIRS=os.path.join(current_dir.parents[0], "DataSetAll")
OUTPUT_DIRS=os.path.join(current_dir, "Results")


#This function calculate TCP value for a given structure
def TCP_PoissonLQ_cal(RS_Filename, RD_filename, dose_total, dose_per_frac, ab_ratio, D50_val, gamma, structure_name):
    # dose_total, dose_per_frac, ab_ratio: (see getData)
    # D50_val (changable parameter): dose giving a 50% response probability (in EQD2 (Equivalent dose given in 2Gy) unit)
    # gamma (changable parameter): maximum normalized gradient of the dose response curve 
    rt_struct = dicomparser.DicomParser(RS_Filename) #Read structure file
    rt_dose = dicomparser.DicomParser(RD_filename)   #Read dose file
    structure_data = rt_struct.GetStructures()
    for idnumber in structure_data:
        if (structure_data[idnumber]['name']==structure_name):
            CDVH = dvhcalc.get_dvh(RS_Filename, RD_filename, structure_data[idnumber]['id'])
            CDVH = CDVH.differential
            tcpmodel = TcpEmpirical(d50=Dose.gy(D50_val, dose_type=DoseType.EQD2), gamma=gamma)
            dose_array = DoseBag.create(data=0.5*(CDVH.bins[0:-1]+CDVH.bins[1:]), 
                                        unit=DoseUnit.GY,
                                        dose_type=DoseType.PHYSICAL_DOSE)
            volume_array_in_cc = CDVH.counts
            tcp = tcpmodel.response_from_pysical_dose(
                                dose_array_in_physical_dose=dose_array,
                                volume_array=volume_array_in_cc,
                                ab_ratio=Dose.gy(ab_ratio),
                                nfx=int(dose_total/dose_per_frac))
    #print("TCP corresponding to ",structure_name, " = " , tcp)
    return tcp

# This function calculate NTCP value
def NTCP_LKB_cal(RS_Filename, RD_filename, dose_total, dose_per_frac, ab_ratio, D50_val, m, n, structure_name):
    # dose_total, dose_per_frac, ab_ratio: (see getData)
    # TD50_val (changable parameter): dose giving a 50% response probability (in EQD2 (Equivalent dose given in 2Gy) unit)
    # m, n (changable parameter): (m) slope of the response curve, (n) parameter reflecting the biologigical properties
    #                                                                  of the organ specifying volume dependence 
    
    rt_struct = dicomparser.DicomParser(RS_Filename) #Read structure file
    rt_dose = dicomparser.DicomParser(RD_filename)   #Read dose file
    structure_data = rt_struct.GetStructures()
    for idnumber in structure_data:
        if (structure_data[idnumber]['name']==structure_name):
            CDVH = dvhcalc.get_dvh(RS_Filename, RD_filename, structure_data[idnumber]['id'])
            CDVH = CDVH.differential
            ntcpmodel = LKB(td50=Dose.gy(D50_val, dose_type=DoseType.EQD2), m=m, n=n)
            dose_array = DoseBag.create(data=0.5*(CDVH.bins[0:-1]+CDVH.bins[1:]), 
                                        unit=DoseUnit.GY,
                                        dose_type=DoseType.PHYSICAL_DOSE)
            volume_array_in_cc = CDVH.counts
            ntcp = ntcpmodel.response_from_pysical_dose(
                                dose_array_in_physical_dose=dose_array,
                                volume_array=volume_array_in_cc,
                                ab_ratio=Dose.gy(ab_ratio),
                                nfx=int(dose_total/dose_per_frac))
    #print("NTCP corresponding to ",structure_name, " = " , ntcp)
    return ntcp

# This function calculate EUD value
def EUD_calculation(RS_Filename, RD_filename, dose_total, dose_per_frac, ab_ratio, a, structure_name):
    rt_struct = dicomparser.DicomParser(RS_Filename) #Read structure file
    rt_dose = dicomparser.DicomParser(RD_filename)   #Read dose file
    structure_data = rt_struct.GetStructures()
    EUD = 0.0
    for idnumber in structure_data:
        if (structure_data[idnumber]['name']==structure_name):
            CDVH = dvhcalc.get_dvh(RS_Filename, RD_filename, structure_data[idnumber]['id'])
            CDVH = CDVH.differential
            physic_dose = 0.5*(CDVH.bins[0:-1]+CDVH.bins[1:])
            #convert physic dose to EQD2
            nfx = int(dose_total/dose_per_frac)
            EQD2 = physic_dose * (ab_ratio + physic_dose/nfx) / (ab_ratio+2)
            EUD = ((CDVH.counts/CDVH.counts.sum()*EQD2**a).sum())**(1.0/a)
    #print("EUD corresponding to ",structure_name, " = " , EUD)
    return EUD
    
#This function get data from RT and RD files and calculate some indirect values
def getData(Site, ID, Age, Sex,RS_Filename, RD_Filename, dose_total, dose_per_frac, PTV_name, Bladder_name, Bowel_name, FemurL_name, FemurR_name):
    #structure filename and dose file name
    #dose_total: total dose of the treatment plan
    #dose_per_frac: dose per fraction treatment
    #ab_ratio: alpha/beta value
    
    RS_Filename_path = os.path.join(DATA_DIRS, str(Site), str(ID), RS_Filename)
    RD_Filename_path  = os.path.join(DATA_DIRS, str(Site), str(ID), RD_Filename)

    #Read structure file
    rt_struct = dicomparser.DicomParser(RS_Filename_path)
    #Read dose file
    rt_dose = dicomparser.DicomParser(RD_Filename_path)   

    # Get structure_data
    structure_data = rt_struct.GetStructures()
    for idnumber in structure_data:
        print(structure_data[idnumber]['name'])
    
    # parameter given by DThanhTai 
    ab_ratio_PVT = 5
    D50_val_PVT = 30.89
    gamma_PVT = 0.338
    a_par_PVT = 26.5
    
    ab_ratio_bladder = 8 
    D50_val_bladder = 80
    m_bladder = 0.19
    n_bladder = 0.01
    
    ab_ratio_Bowel = 3 
    D50_val_Bowel = 80
    m_Bowel = 0.13
    n_Bowel = 0.09

    ab_ratio_Femur = 6 
    D50_val_Femur = 65
    m_Femur = 0.12
    n_Femur = 0.25
    
    GTV_volume = "None"
    PTV_volume = "None"
    PTV_D90    = "None"
    PTV_D98    = "None"
    PTV_V100    = "None"
    PTV_Dmean  = "None"
    PTV_EUD    = "None"
    PTV_CI     = "None"
    PTV_HI     = "None"
    PTV_TCP    = "None"
    PTV_BED    = "None"
    
    Bladder_volume = "None"
    Bladder_D90   = "None"
    Bladder_D98   = "None"
    Bladder_V100  = "None"
    Bladder_Dmean = "None"
    Bladder_NTCP  = "None"
       
    Bowel_volume = "None"
    Bowel_D90     = "None"
    Bowel_D98     = "None"
    Bowel_V100    = "None"
    Bowel_Dmean   = "None"
    Bowel_NTCP    = "None"
    
    FemurL_volume  = "None"
    FemurL_D90     = "None"
    FemurL_D98     = "None"
    FemurL_V100    = "None"
    FemurL_Dmean   = "None"
    FemurL_NTCP    = "None"
    
    FemurR_volume  = "None"
    FemurR_D90     = "None"
    FemurR_D98     = "None"
    FemurR_V100    = "None"
    FemurR_Dmean   = "None"
    FemurR_NTCP    = "None"
    
    # loop through structure_data
    for idnumber in structure_data:
        # PTV 
        if (structure_data[idnumber]['name']==PTV_name):
            CDVH_PTV = dvhcalc.get_dvh(RS_Filename_path, RD_Filename_path, structure_data[idnumber]['id'])
            PTV_volume = getattr(CDVH_PTV, 'volume')
            PTV_D2     = getattr(CDVH_PTV, 'D2').value 
            PTV_D90    = getattr(CDVH_PTV, 'D90').value 
            PTV_D98    = getattr(CDVH_PTV, 'D98').value
            PTV_V100   = getattr(CDVH_PTV, 'V'+str(dose_total)+'Gy').value/CDVH_PTV.volume*100
            PTV_Dmean  = getattr(CDVH_PTV, 'mean')
            PTV_HI     = (PTV_D2-PTV_D98)/dose_total
            PTV_BED    = PTV_Dmean*(1.0+dose_per_frac/ab_ratio_PVT)
            PTV_EUD    = EUD_calculation(RS_Filename_path,RD_Filename_path,dose_total,dose_per_frac,ab_ratio_PVT,a_par_PVT,PTV_name)
            PTV_TCP    = TCP_PoissonLQ_cal(RS_Filename_path,RD_Filename_path,dose_total,dose_per_frac,ab_ratio_PVT,D50_val_PVT,gamma_PVT,PTV_name)
        
        # Bladder
        if (structure_data[idnumber]['name']==Bladder_name):
            CDVH_Bladder = dvhcalc.get_dvh(RS_Filename_path, RD_Filename_path, structure_data[idnumber]['id'])
            Bladder_volume = getattr(CDVH_Bladder, 'volume')
            Bladder_D2     = getattr(CDVH_Bladder, 'D2').value 
            Bladder_D90    = getattr(CDVH_Bladder, 'D90').value 
            Bladder_D98    = getattr(CDVH_Bladder, 'D98').value
            Bladder_V100   = getattr(CDVH_Bladder, 'V'+str(dose_total)+'Gy').value/CDVH_Bladder.volume*100
            Bladder_Dmean  = getattr(CDVH_Bladder, 'mean')
            Bladder_NTCP = NTCP_LKB_cal(RS_Filename_path,RD_Filename_path,dose_total,dose_per_frac,ab_ratio_bladder, D50_val_bladder, m_bladder, n_bladder,Bladder_name)            

        # Bowel
        if (structure_data[idnumber]['name']==Bowel_name):
            CDVH_Bowel = dvhcalc.get_dvh(RS_Filename_path, RD_Filename_path, structure_data[idnumber]['id'])
            Bowel_volume = getattr(CDVH_Bowel, 'volume')
            Bowel_D2     = getattr(CDVH_Bowel, 'D2').value 
            Bowel_D90    = getattr(CDVH_Bowel, 'D90').value 
            Bowel_D98    = getattr(CDVH_Bowel, 'D98').value
            Bowel_V100   = getattr(CDVH_Bowel, 'V'+str(dose_total)+'Gy').value/CDVH_Bowel.volume*100
            Bowel_Dmean  = getattr(CDVH_Bowel, 'mean')
            Bowel_NTCP = NTCP_LKB_cal(RS_Filename_path,RD_Filename_path,dose_total,dose_per_frac,ab_ratio_Bowel, D50_val_Bowel, m_Bowel, n_Bowel,Bowel_name)  

        # Femur Left
        if (structure_data[idnumber]['name']==FemurL_name):
            CDVH_FemurL = dvhcalc.get_dvh(RS_Filename_path, RD_Filename_path, structure_data[idnumber]['id'])
            FemurL_volume = getattr(CDVH_FemurL, 'volume')
            FemurL_D2     = getattr(CDVH_FemurL, 'D2').value 
            FemurL_D90    = getattr(CDVH_FemurL, 'D90').value 
            FemurL_D98    = getattr(CDVH_FemurL, 'D98').value
            FemurL_V100   = getattr(CDVH_FemurL, 'V'+str(dose_total)+'Gy').value/CDVH_FemurL.volume*100
            FemurL_Dmean  = getattr(CDVH_FemurL, 'mean')
            FemurL_NTCP   = NTCP_LKB_cal(RS_Filename_path,RD_Filename_path,dose_total,dose_per_frac,ab_ratio_Femur, D50_val_Femur, m_Femur, n_Femur,FemurL_name)

        # Femur Right
        if (structure_data[idnumber]['name']==FemurL_name):
            CDVH_FemurR = dvhcalc.get_dvh(RS_Filename_path, RD_Filename_path, structure_data[idnumber]['id'])
            FemurR_volume = getattr(CDVH_FemurR, 'volume')
            FemurR_D2     = getattr(CDVH_FemurR, 'D2').value 
            FemurR_D90    = getattr(CDVH_FemurR, 'D90').value 
            FemurR_D98    = getattr(CDVH_FemurR, 'D98').value
            FemurR_V100   = getattr(CDVH_FemurR, 'V'+str(dose_total)+'Gy').value/CDVH_FemurR.volume*100
            FemurR_Dmean  = getattr(CDVH_FemurR, 'mean')
            FemurR_NTCP = NTCP_LKB_cal(RS_Filename_path,RD_Filename_path,dose_total,dose_per_frac,ab_ratio_Femur, D50_val_Femur, m_Femur, n_Femur,FemurR_name)          
    
    if ((PTV_volume!="None") and  (Bladder_volume!="None") and (FemurL_volume!="None") and (FemurR_volume!="None") and (Bowel_volume!="None")):
        PTV_V95  = getattr(CDVH_PTV, 'V'+str(0.95*dose_total)+'Gy').value/CDVH_PTV.volume*100
        Bladder_V95  = getattr(CDVH_Bladder, 'V'+str(0.95*dose_total)+'Gy').value/CDVH_Bladder.volume*100
        Bowel_V95  = getattr(CDVH_Bowel, 'V'+str(0.95*dose_total)+'Gy').value/CDVH_Bowel.volume*100
        FemurL_V95  = getattr(CDVH_FemurL, 'V'+str(0.95*dose_total)+'Gy').value/CDVH_FemurL.volume*100
        FemurR_V95  = getattr(CDVH_FemurR, 'V'+str(0.95*dose_total)+'Gy').value/CDVH_FemurR.volume*100
        VRI = PTV_V95 + Bladder_V95 + Bowel_V95 + FemurL_V95 + FemurR_V95
        PTV_CI     = PTV_V95*PTV_V95/(100*VRI)
    
    return {
        "Site": Site,
        "ID": ID,
        "Age": Age,
        "Sex": Sex,
        "RS_Filename": RS_Filename,
        "RD_Filename": RD_Filename,
        "dose_total": dose_total,
        "dose_per_frac": dose_per_frac,
        "PTV_volume": PTV_volume,
        "PTV_D90": PTV_D90,
        "PTV_D98": PTV_D98,
        "PTV_V100": PTV_V100,
        "PTV_Dmean": PTV_Dmean,
        "PTV_HI": PTV_HI,
        "PTV_CI": PTV_CI,
        "PTV_BED": PTV_BED,
        "Bladder_D90": Bladder_D90,
        "Bladder_D98": Bladder_D98,
        "Bladder_V100": Bladder_V100,
        "Bladder_Dmean": Bladder_Dmean,
        "Bowel_D90": Bowel_D90,
        "Bowel_D98": Bowel_D98,
        "Bowel_V100": Bowel_V100,
        "Bowel_Dmean": Bowel_Dmean,
        "FemurL_D90": FemurL_D90,
        "FemurL_D98": FemurL_D98,
        "FemurL_V100": FemurL_V100,
        "FemurL_Dmean": FemurL_Dmean,
        "FemurR_D90": FemurR_D90,
        "FemurR_D98": FemurR_D98,
        "FemurR_V100": FemurR_V100,
        "FemurR_Dmean": FemurR_Dmean,
        "PTV_TCP": PTV_TCP,
        "Bladder_NTCP": Bladder_NTCP,
        "Bowel_NTCP": Bowel_NTCP,
        "FemurL_NTCP": FemurL_NTCP,
        "FemurR_NTCP": FemurR_NTCP
    }      

### TESTING #####
Site = 'MaiThaoTest' 
ID = '101'
Age = '1986'
Sex = 'Male'
RS_Filename ='RS_503.dcm'
RD_Filename ='RD_test.dcm'
dose_total=45
dose_per_frac=1.8
PTV_name='PTV4500'
Bladder_name='Bladder'
Bowel_name='Bowel_bag'
FemurL_name='FemoralHead_L'
FemurR_name='FemoralHead_L'

data = getData(Site, ID, Age, Sex,RS_Filename, RD_Filename, dose_total, dose_per_frac, PTV_name, Bladder_name, Bowel_name, FemurL_name, FemurR_name)

print(data)

####################

#RUN MULTIPLE CASE

columns = [
    "Site", "ID", "Age", "Sex",
    "RS_Filename", "RD_Filename",
    "dose_total", "dose_per_frac",
    "PTV_name", "Bladder_name", "Bowel_name",
    "FemurL_name", "FemurR_name"
]
   
# # Read CSV without header, and assign column names
# df_info = pd.read_csv(r"D:\OneDrive\02_OtherResearches\00_multisites\DataSetAll\patientInfo.csv", header=None, names=columns, skiprows=3)

# all_data = []

# # Loop through each patient
# for _, row in df_info.iterrows():
    # Site = row['Site']
    # ID = row['ID']
    # Age = row['Age']
    # Sex = row['Sex']
    # RS_Filename = row['RS_Filename']
    # RD_Filename = row['RD_Filename']
    # dose_total = row['dose_total']
    # dose_per_frac = row['dose_per_frac']
    # PTV_name = row['PTV_name']
    # Bladder_name = row['Bladder_name']
    # Bowel_name = row['Bowel_name']
    # FemurL_name = row['FemurL_name']
    # FemurR_name = row['FemurR_name']

    # # Call your function
    # try:
        # print(ID)
        # result = getData(Site, ID, Age, Sex,
                        # RS_Filename, RD_Filename,
                        # dose_total, dose_per_frac,
                        # PTV_name, Bladder_name, Bowel_name,
                        # FemurL_name, FemurR_name)
        # all_data.append(result)
        # # print(result)
        # # print(PTV_name)
    # except Exception as e:
        # print(f"⚠️ Error processing patient {ID}: {e}")

# # Save results
# df_output = pd.DataFrame(all_data)
    
# df_output.to_csv(OUTPUT_DIRS+r"\mutisites_calculated_data.csv", index=False)    
          
        
    
    
