#%%
from dicompylercore import dicomparser, dvh, dvhcalc
import numpy as np
from pyradiobiology import *
#%% 
def get_structure_dvh(rs_file, rd_file, structure_name):
    """Helper function to get DVH data for a structure."""
    rt_struct = dicomparser.DicomParser(rs_file)
    rt_dose = dicomparser.DicomParser(rd_file)
    structure_data = rt_struct.GetStructures()
    
    for id_num, struct in structure_data.items():
        if struct['name'] == structure_name:
            dvh_data = dvhcalc.get_dvh(rs_file, rd_file, struct['id'])
            return dvh_data.differential
    return None
#%%
def get_dose_volume_arrays(dvh_data):
    """Extract dose and volume arrays from DVH data.

    This function processes DVH (Dose Volume Histogram) data to create arrays of dose values
    and their corresponding volumes.

    Args:
        dvh_data: A DVH data object containing bins and counts attributes, where bins 
            represent dose bin edges and counts represent volume data.

    Returns:
        tuple: A tuple containing:
            - dose_array (DoseBag): Array of dose values in Gray units, representing the 
              midpoints of dose bins
            - counts (array): Array of volume values corresponding to each dose bin

    Example:
        >>> dose_arr, vol_arr = get_dose_volume_arrays(dvh_data)
    """
    """Helper function to create dose and volume arrays."""
    dose_array = DoseBag.create(
        data=0.5*(dvh_data.bins[0:-1] + dvh_data.bins[1:]),
        unit=DoseUnit.GY,
        dose_type=DoseType.PHYSICAL_DOSE
    )
    return dose_array, dvh_data.counts

def TCP_PoissonLQ_cal(rs_file, rd_file, dose_total, dose_per_frac, ab_ratio, d50_val, gamma, structure_name):
    """Calculate TCP (Tumor Control Probability) value using Poisson LQ (Linear Quadratic) model.
    Args:
        rs_file (str): Path to the RS (Structure) DICOM file
        rd_file (str): Path to the RD (Dose) DICOM file
        dose_total (float): Total prescribed dose in Gy
        dose_per_frac (float): Dose per fraction in Gy
        ab_ratio (float): Alpha/Beta ratio value for the tissue
        d50_val (float): D50 value (dose giving 50% probability of tumor control) in Gy
        gamma (float): Normalized slope of the dose-response curve at D50
        structure_name (str): Name of the structure/organ to analyze
    Returns:
        float: TCP value between 0 and 1, or None if structure data cannot be found
    Note:
        This function uses the Poisson Linear-Quadratic model to calculate TCP.
        It requires valid DICOM RS and RD files containing the structure and dose information.
    """
    """Calculate TCP value using Poisson LQ model."""
    dvh_data = get_structure_dvh(rs_file, rd_file, structure_name)
    if dvh_data is None:
        return None
    
    tcp_model = TcpEmpirical(
        d50=Dose.gy(d50_val, dose_type=DoseType.EQD2), 
        gamma=gamma
    )
    dose_array, volume_array = get_dose_volume_arrays(dvh_data)
    
    return tcp_model.response_from_pysical_dose(
        dose_array_in_physical_dose=dose_array,
        volume_array=volume_array,
        ab_ratio=Dose.gy(ab_ratio),
        nfx=int(dose_total/dose_per_frac)
    )

def NTCP_LKB_cal(rs_file, rd_file, dose_total, dose_per_frac, ab_ratio, d50_val, m, n, structure_name):
    """Calculate NTCP value using LKB model."""
    dvh_data = get_structure_dvh(rs_file, rd_file, structure_name)
    if dvh_data is None:
        return None
    
    ntcp_model = LKB(
        td50=Dose.gy(d50_val, dose_type=DoseType.EQD2), 
        m=m, 
        n=n
    )
    dose_array, volume_array = get_dose_volume_arrays(dvh_data)
    
    return ntcp_model.response_from_pysical_dose(
        dose_array_in_physical_dose=dose_array,
        volume_array=volume_array,
        ab_ratio=Dose.gy(ab_ratio),
        nfx=int(dose_total/dose_per_frac)
    )

def EUD_calculation(rs_file, rd_file, dose_total, dose_per_frac, ab_ratio, a, structure_name):
    """Calculate Equivalent Uniform Dose (EUD) for a structure."""
    dvh_data = get_structure_dvh(rs_file, rd_file, structure_name)
    if dvh_data is None:
        return 0.0
    
    physic_dose = 0.5*(dvh_data.bins[0:-1] + dvh_data.bins[1:])
    nfx = int(dose_total/dose_per_frac)
    
    # Convert physical dose to EQD2
    eqd2 = physic_dose * (ab_ratio + physic_dose/nfx) / (ab_ratio + 2)
    volume_ratios = dvh_data.counts/dvh_data.counts.sum()
    
    return ((volume_ratios * eqd2**a).sum())**(1.0/a)

# %%
