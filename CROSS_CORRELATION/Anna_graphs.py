#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Oct 20 17:56:17 2026

@editor: awjaustin
@author: annam
"""

import numpy as np
from matplotlib import pyplot as plt
from astropy import stats
import pandas as pd
import os
import math
import time 

### Sample Settings
sample = 'DR16'
#sample = 'DR9'
#sample = 'both'

### Color code by sample
#CC = 'CIV_blue'
#CC = 'CIV_EW'
#CC = 'HeII_EW'
#CC = 'BI'
#CC = 'BI_vmax'
#CC = 'BI_vmin'
CC = 'log_HeIIEW'

### map color style
#Colorappearance = 'viridis'
Colorappearance = 'viridis_r'


start_time = time.time()
#XQR-30 Properties File
xqrdata = pd.read_csv('https://raw.githubusercontent.com/paolaUWB/DR16Q/Anna/CROSS_CORRELATION/XQR30_Property_Data.csv')

#Rankines info file PRH selected the good cases
infoRankineparent = os.getcwd() + "/DR16parent_DR14RankineInfo.csv"
#infoRankineparent = 'https://raw.githubusercontent.com/paolaUWB/DR16Q/master/CROSS_CORRELATION/DR16parent_DR14RankineInfo.csv'

infoRankineEHVO = os.getcwd() + "/DR16EHVO_DR14RankineInfo_wEHVOspeed.csv"
#infoRankineEHVO = "https://raw.githubusercontent.com/paolaUWB/DR16Q/Liliana/CROSS_CORRELATION/DR16EHVO_DR14RankineInfo_wEHVOspeed_vmax_reordered.csv"

#infoRankineparent_DR9 = os.getcwd() + "/DR16parent_DR14RankineInfo.csv"
infoRankineparent_DR9 = "https://raw.githubusercontent.com/paolaUWB/DR16Q/Liliana/CROSS_CORRELATION/DR9parent_DR14RankineInfo.csv"

#infoRankineEHVO_DR9 = os.getcwd() + "/DR16EHVO_DR14RankineInfo_wEHVOspeed.csv"
infoRankineEHVO_DR9 = "https://raw.githubusercontent.com/paolaUWB/DR16Q/Liliana/CROSS_CORRELATION/DR9EHVO_DR14RankineInfo_wEHVOspeed_vmax_reordered.csv"

RH_parent_16 = os.getcwd() + "/DR16_parent_sample.csv"
#RH_parent_16= 'https://raw.githubusercontent.com/paolaUWB/DR16Q/master/CROSS_CORRELATION/DR16_parent_sample.csv'

RH_DR16_BIspeed_corr = os.getcwd() + "/EHVO_DR16_list_wBIspeed_corrected_depth"

#Extracting values from Rankines info file for EHVO Parent
dfRPA = pd.read_csv(infoRankineparent, header=None)
dfRHV = pd.read_csv(infoRankineEHVO, header=0)
dfRPA_9 = pd.read_csv(infoRankineparent_DR9, header=None)
dfRHV_9 = pd.read_csv(infoRankineEHVO_DR9, header=0)

#Extracting Values from XQR-30 Properties Files
xqr_loglbol = np.array(xqrdata["Log_Lbol"])
xqr_logmbh = np.array(xqrdata["Log_bhm_civ"])
xqr_edd = np.array(xqrdata["edd_civ"])
xqr_logedd = np.log10(xqr_edd)
xqr_EHVOstatus = np.array(xqrdata["status"])
xqr_bs = np.array(xqrdata["CIV_Emission_Blueshift"])

#XQR30: Separating Quasars by type using the midZstatus column of the csv
xqr_EHVO = (xqr_EHVOstatus == "EHVO")
xqr_nonBAL = (xqr_EHVOstatus == "nBAL")
xqr_BAL = (xqr_EHVOstatus == 'BAL')
xqr_unknown = (xqr_EHVOstatus == "N/A")

def safe_log10(arr):
  arr = np.array(arr)
  arr[arr <= 0] = np.nan
  return np.log10(arr)


#EHVO Physical Properties-----------------------------------------------------------
xqr_lbol_EHVO = xqr_loglbol[xqr_EHVO]
xqr_mbh_EHVO = xqr_logmbh[xqr_EHVO]
xqr_edd_EHVO = xqr_logedd[xqr_EHVO]
xqr_bs_EHVO = xqr_bs[xqr_EHVO]


#Parent Physical Properties-----------------------------------------------------------

xqr_nonBALlbol = xqr_loglbol[xqr_nonBAL]
xqr_nonBALmbh = xqr_logmbh[xqr_nonBAL]
xqr_nonBALedd = xqr_logedd[xqr_nonBAL]
xqr_bs_nonBAL = xqr_bs[xqr_nonBAL]
xqr_BALlbol = xqr_loglbol[xqr_BAL]
xqr_BALmbh = xqr_logmbh[xqr_BAL]
xqr_BALedd = xqr_logedd[xqr_BAL]
xqr_bs_BAL = xqr_bs[xqr_BAL]

xqr_lbol_Parent = np.concatenate([xqr_nonBALlbol, xqr_BALlbol])
xqr_mbh_Parent = np.concatenate([xqr_nonBALmbh, xqr_BALmbh])
xqr_edd_Parent = np.concatenate([xqr_nonBALedd, xqr_BALedd])
xqr_bs_Parent = np.concatenate([xqr_bs_nonBAL, xqr_bs_BAL])

xqr_bs_both = np.concatenate([xqr_bs_Parent, xqr_bs_EHVO])


###DR16###
#for parent sample
Parentin16Rank_mbh =dfRPA[dfRPA.columns[16]].to_numpy()
Parentin16Rank_lbol =dfRPA[dfRPA.columns[17]].to_numpy()
Parentin16Rank_redd =dfRPA[dfRPA.columns[18]].to_numpy()
Parentin16Rank_CivBlue =dfRPA[dfRPA.columns[5]].to_numpy()
Parentin16Rank_CivEW =dfRPA[dfRPA.columns[6]].to_numpy()
Parentin16Rank_HeIIEW =dfRPA[dfRPA.columns[7]].to_numpy()

Parentin16Rank_BI_BI =dfRPA[dfRPA.columns[10]].to_numpy()
Parentin16Rank_BI_vmax =dfRPA[dfRPA.columns[11]].to_numpy()
Parentin16Rank_BI_vmin =dfRPA[dfRPA.columns[12]].to_numpy()

Parentin16Rank_logHeIIEW = np.log10(Parentin16Rank_HeIIEW)
Parentin16Rank_logBI_BI = np.log10(Parentin16Rank_BI_BI)
Parentin16Rank_logBI_vmax = np.log10(Parentin16Rank_BI_vmax)
Parentin16Rank_logBI_vmin = np.log10(Parentin16Rank_BI_vmin)


#for EHVOs
EHVOin16Rank_mbh =dfRHV[dfRHV.columns[16]].to_numpy()
EHVOin16Rank_lbol =dfRHV[dfRHV.columns[17]].to_numpy()
EHVOin16Rank_redd =dfRHV[dfRHV.columns[18]].to_numpy()
EHVOin16Rank_CivBlue =dfRHV[dfRHV.columns[5]].to_numpy()
EHVOin16Rank_CivEW =dfRHV[dfRHV.columns[6]].to_numpy()
EHVOin16Rank_HeIIEW =dfRHV[dfRHV.columns[7]].to_numpy()

EHVOin16Rank_BI_BI =dfRHV[dfRHV.columns[10]].to_numpy()
EHVOin16Rank_BI_vmax =dfRHV[dfRHV.columns[11]].to_numpy()
EHVOin16Rank_BI_vmin =dfRHV[dfRHV.columns[12]].to_numpy()

EHVOin16Rank_logHeIIEW = np.log10(EHVOin16Rank_HeIIEW)
#EHVOin16Rank_logBI_BI = np.log10(EHVOin16Rank_BI_BI)
#EHVOin16Rank_logBI_vmax = np.log10(EHVOin16Rank_BI_vmax)
#EHVOin16Rank_logBI_vmin = np.log10(EHVOin16Rank_BI_vmin)


###DR9###

#for parent sample
Parentin9Rank_mbh=dfRPA_9[dfRPA_9.columns[16]].to_numpy()
Parentin9Rank_lbol=dfRPA_9[dfRPA_9.columns[17]].to_numpy()
Parentin9Rank_redd=dfRPA_9[dfRPA_9.columns[18]].to_numpy()
Parentin9Rank_CivBlue=dfRPA_9[dfRPA_9.columns[5]].to_numpy()
Parentin9Rank_CivEW=dfRPA_9[dfRPA_9.columns[6]].to_numpy()
Parentin9Rank_HeIIEW=dfRPA[dfRPA.columns[7]].to_numpy()

Parentin9Rank_logHeIIEW = np.log10(Parentin9Rank_HeIIEW)

Parentin9Rank_BI_BI =dfRPA[dfRPA.columns[10]].to_numpy()
Parentin9Rank_BI_vmax =dfRPA[dfRPA.columns[11]].to_numpy()
Parentin9Rank_BI_vmin =dfRPA[dfRPA.columns[12]].to_numpy()

#for EHVOs

EHVOin9Rank_mbh=dfRHV_9[dfRHV_9.columns[16]].to_numpy()
EHVOin9Rank_lbol=dfRHV_9[dfRHV_9.columns[17]].to_numpy()
EHVOin9Rank_redd=dfRHV_9[dfRHV_9.columns[18]].to_numpy()
EHVOin9Rank_CivBlue=dfRHV_9[dfRHV_9.columns[5]].to_numpy()
EHVOin9Rank_CivEW=dfRHV_9[dfRHV_9.columns[6]].to_numpy()
EHVOin9Rank_HeIIEW=dfRPA[dfRPA.columns[7]].to_numpy()

EHVOin9Rank_logHeIIEW = np.log10(EHVOin9Rank_HeIIEW)

EHVOin9Rank_BI_BI =dfRHV[dfRHV.columns[10]].to_numpy()
EHVOin9Rank_BI_vmax =dfRHV[dfRHV.columns[11]].to_numpy()
EHVOin9Rank_BI_vmin =dfRHV[dfRHV.columns[12]].to_numpy()


###Combined DR9 and DR16 Arrays###

#Parent Sample
parentboth_mbh = np.concatenate([Parentin9Rank_mbh, Parentin16Rank_mbh])
parentboth_lbol = np.concatenate([Parentin9Rank_lbol, Parentin16Rank_lbol])
parentboth_redd = np.concatenate([Parentin9Rank_redd, Parentin16Rank_redd])
parentboth_CivBlue = np.concatenate([Parentin9Rank_CivBlue, Parentin16Rank_CivBlue])
parentboth_CivEW = np.concatenate([Parentin9Rank_CivEW, Parentin16Rank_CivEW])
parentboth_HeIIEW = np.concatenate([Parentin9Rank_HeIIEW, Parentin16Rank_HeIIEW])

parentboth_BI_BI = np.concatenate([Parentin9Rank_BI_BI,Parentin16Rank_BI_BI])
parentboth_BI_vmax = np.concatenate([Parentin9Rank_BI_vmax,Parentin16Rank_BI_vmax])
parentboth_BI_vmin = np.concatenate([Parentin9Rank_BI_vmin,Parentin16Rank_BI_vmin])

parentboth_logHeIIEW = np.log10(parentboth_HeIIEW) 



#EHVOs
EHVOboth_mbh = np.concatenate([EHVOin9Rank_mbh, EHVOin16Rank_mbh])
EHVOboth_lbol = np.concatenate([EHVOin9Rank_lbol, EHVOin16Rank_lbol])
EHVOboth_redd = np.concatenate([EHVOin9Rank_redd, EHVOin16Rank_redd])
EHVOboth_CivBlue = np.concatenate([EHVOin9Rank_CivBlue, EHVOin16Rank_CivBlue])
EHVOboth_CivEW = np.concatenate([EHVOin9Rank_CivEW, EHVOin16Rank_CivEW])
EHVOboth_HeIIEW = np.concatenate([EHVOin9Rank_HeIIEW, EHVOin16Rank_HeIIEW])

EHVOboth_BI_BI = np.concatenate([EHVOin9Rank_BI_BI,EHVOin16Rank_BI_BI])
EHVOboth_BI_vmax = np.concatenate([EHVOin9Rank_BI_vmax,EHVOin16Rank_BI_vmax])
EHVOboth_BI_vmin = np.concatenate([EHVOin9Rank_BI_vmin,EHVOin16Rank_BI_vmin])

EHVOboth_logHeIIEW = np.log10(EHVOboth_HeIIEW)



###'Good' Values, Coatman et al. 2017 cutoff for Black hole mass (and thus eddington ratio) plots 
bb9 = np.where(Parentin9Rank_CivBlue > 500)
bb9_EHVO = np.where(EHVOin9Rank_CivBlue > 500)
bb16 = np.where(Parentin16Rank_CivBlue > 500)
bb16_EHVO = np.where(EHVOin16Rank_CivBlue > 500)
bb_both = np.where(parentboth_CivBlue > 500)
bbboth_EHVO = np.where(EHVOboth_CivBlue > 500)

#bbXQR_nonBAL = np.where(xqr_bs_nonBAL > 500)
#bbXQR_BAL = np.where(xqr_bs_BAL > 500)
#bbXQR_EHVO = np.where(xqr_bs_EHVO > 500)

#highbsEHVO = np.where(EHVOboth_CivBlue > 2500)



###mask zero values for BI
bb9_BI = np.where(Parentin9Rank_BI_BI > 1)
bb9_BIvmax = np.where(Parentin9Rank_BI_vmax > 1)
bb9_BIvmin = np.where(Parentin9Rank_BI_vmin > 1)

bb16_BI = np.where(Parentin16Rank_BI_BI > 1)
bb16_BIvmax = np.where(Parentin16Rank_BI_vmax > 1)
bb16_BIvmin = np.where(Parentin16Rank_BI_vmin > 1)

bbboth_BI = np.where(parentboth_BI_BI > 1)
bbboth_BIvmax = np.where(parentboth_BI_vmax > 1)
bbboth_BIvmin = np.where(parentboth_BI_vmin > 1)


bb9BI_EHVO = np.where(EHVOin9Rank_BI_BI > 1)
bb9BIvmax_EHVO = np.where(EHVOin9Rank_BI_vmax > 1)
bb9BIvmin_EHVO = np.where(EHVOin9Rank_BI_vmin > 1)

bb16BI_EHVO = np.where(EHVOin16Rank_BI_BI > 1)
bb16BIvmax_EHVO = np.where(EHVOin16Rank_BI_vmax > 1)
bb16BIvmin_EHVO = np.where(EHVOin16Rank_BI_vmin > 1)

bbbothBI_EHVO = np.where(EHVOboth_BI_BI > 1)
bbbothBIvmax_EHVO = np.where(EHVOboth_BI_vmax > 1)
bbbothBIvmin_EHVO = np.where(EHVOboth_BI_vmin > 1)



#Combined EHVO and Parent Blueshift Arrays for Color Map
#c_DR16_CivBlue = np.concatenate([Parentin16Rank_CivBlue[bb16], EHVOin16Rank_CivBlue[bb16_EHVO]])
#c_DR9_CivBlue = np.concatenate([Parentin9Rank_CivBlue[bb9], EHVOin9Rank_CivBlue])
#c_both_CivBlue = np.concatenate([parentboth_CivBlue[bb_both], EHVOboth_CivBlue[bbboth_EHVO]])

#COMBINED EHVO and Parent CIV Equivalent Width Arrays for Color Map
#c_DR16_CivEW = np.concatenate([Parentin16Rank_CivEW[bb16], EHVOin16Rank_CivEW[bb16_EHVO]])
#c_DR9_CivEW = np.concatenate([Parentin9Rank_CivEW[bb9], EHVOin9Rank_CivEW])
#c_both_CivEW = np.concatenate([parentboth_CivEW[bb_both], EHVOboth_CivEW[bbboth_EHVO]])

#COMBINED EHVO and Parent He II Equivalent Width Arrays for Color Map
#c_DR16_HeIIEW = np.concatenate([Parentin16Rank_HeIIEW[bb16], EHVOin16Rank_HeIIEW[bb16_EHVO]])
#c_DR9_HeIIEW = np.concatenate([Parentin9Rank_HeIIEW[bb9], EHVOin9Rank_HeIIEW])
#c_both_HeIIEW = np.concatenate([parentboth_HeIIEW[bb_both], EHVOboth_HeIIEW[bbboth_EHVO]])
#c_both_logHeIIEW = safe_log10(c_both_HeIIEW)

if sample == "DR16":
    Parent_mbh = Parentin16Rank_mbh
    Parent_lbol = Parentin16Rank_lbol
    Parent_redd = Parentin16Rank_redd
    parent_CIVblue = Parentin16Rank_CivBlue
    parent_CIVEW = Parentin16Rank_CivEW
    parent_HeIIEW = Parentin16Rank_HeIIEW
    parent_logHeII = Parentin16Rank_logHeIIEW
    parent_BI = Parentin16Rank_BI_BI
    parent_BIvmax = Parentin16Rank_BI_vmax
    parent_BIvmin = Parentin16Rank_BI_vmin
    CIVbbpar = bb16
    BIbbpar = bb16_BI
    BIvmaxbbpar = bb16_BIvmax
    BIvminbbpar = bb16_BIvmin
    
    EHVO_mbh = EHVOin16Rank_mbh
    EHVO_lbol = EHVOin16Rank_lbol
    EHVO_redd = EHVOin16Rank_redd
    EHVO_CIVblue = EHVOin16Rank_CivBlue
    EHVO_CIVEW = EHVOin16Rank_CivEW
    EHVO_HeIIEW = EHVOin16Rank_HeIIEW
    EHVO_logHeII = EHVOin16Rank_logHeIIEW 
    EHVO_BI = EHVOin16Rank_BI_BI
    EHVO_BIvmax = EHVOin16Rank_BI_vmax
    EHVO_BIvmin = EHVOin16Rank_BI_vmin
    CIVbbEHVO = bb16_EHVO
    BIbbEHVO = bb16BI_EHVO
    BIvmaxbbEHVO = bb16BIvmax_EHVO
    BIvminbbEHVO = bb16BIvmin_EHVO

if sample == "DR9":
    Parent_mbh = Parentin9Rank_mbh
    Parent_lbol = Parentin9Rank_lbol
    Parent_redd = Parentin9Rank_redd
    parent_CIVblue = EHVOin9Rank_CivBlue
    parent_CIVEW = Parentin9Rank_CivEW
    parent_HeIIEW = Parentin9Rank_HeIIEW
    parent_logHeII = Parentin9Rank_logHeIIEW
    parent_BI = Parentin9Rank_BI_BI
    parent_BIvmax = Parentin9Rank_BI_vmax
    parent_BIvmin = Parentin9Rank_BI_vmin
    CIVbbpar = bb9
    BIbbpar = bb9_BI
    BIvmaxbbpar = bb9_BIvmax
    BIvminbbpar = bb9_BIvmin
    
    EHVO_mbh = EHVOin9Rank_mbh
    EHVO_lbol = EHVOin9Rank_lbol
    EHVO_redd = EHVOin9Rank_redd
    EHVO_CIVblue = EHVOin9Rank_CivBlue
    EHVO_CIVEW = EHVOin9Rank_CivEW
    EHVO_HeIIEW = EHVOin9Rank_HeIIEW
    EHVO_logHeII = EHVOin9Rank_logHeIIEW 
    EHVO_BI = EHVOin9Rank_BI_BI
    EHVO_BIvmax = EHVOin9Rank_BI_vmax
    EHVO_BIvmin = EHVOin9Rank_BI_vmin
    CIVbb9EHVO = bb9_EHVO
    BIbb9EHVO = bb9BI_EHVO
    BIvmaxbbEHVO = bb9BIvmax_EHVO
    BIvminbbEHVO = bb9BIvmin_EHVO
    

if sample == "both":
    Parent_mbh = parentboth_mbh
    Parent_lbol = parentboth_lbol
    Parent_redd = parentboth_redd
    parent_CIVblue = parentboth_CivBlue
    parent_CIVEW = parentboth_CivEW
    parent_HeIIEW = parentboth_HeIIEW
    parent_logHeII = parentboth_logHeIIEW
    parent_BI = parentboth_BI_BI
    parent_BIvmax = parentboth_BI_vmax
    parent_BIvmin = parentboth_BI_vmin
    CIVbbpar = bb_both
    BIbbpar = bbboth_BI
    BIvmaxbbpar = bbboth_BIvmax
    BIvminbbpar = bbboth_BIvmin
    
    EHVO_mbh = EHVOboth_mbh
    EHVO_lbol = EHVOboth_lbol
    EHVO_redd = EHVOboth_redd
    EHVO_CIVblue = EHVOboth_CivBlue
    EHVO_CIVEW = EHVOboth_CivEW
    EHVO_HeIIEW = EHVOboth_HeIIEW
    EHVO_logHeII = EHVOboth_logHeIIEW 
    EHVO_BI = EHVOboth_BI_BI
    EHVO_BIvmax = EHVOboth_BI_vmax
    EHVO_BIvmin = EHVOboth_BI_vmin
    CIVbbEHVO = bbboth_EHVO
    BIbbEHVO = bbbothBI_EHVO
    BIvmaxbbEHVO = bbbothBIvmax_EHVO
    BIvminbbEHVO = bbbothBIvmin_EHVO
    
    
if CC == 'CIV_blue':
    Samplecolormap_parent = parent_CIVblue
    Samplecolormap_EHVO = EHVO_CIVblue
    samplefilterparent = CIVbbpar 
    samplefilterEHVO = CIVbbEHVO
    colorbarname = 'CIV Blueshift (km/s)'
    
if CC == 'CIV_EW':
    Samplecolormap_parent = parent_CIVEW
    Samplecolormap_EHVO = EHVO_CIVEW
    samplefilterparent = np.where(Samplecolormap_parent)
    samplefilterEHVO = np.where(Samplecolormap_EHVO)
    colorbarname = 'CIV EW ($\AA$)'

if CC == 'HeII_EW':
    Samplecolormap_parent = parent_HeIIEW
    Samplecolormap_EHVO = EHVO_HeIIEW
    samplefilterparent = np.where(Samplecolormap_parent >= -100)
    samplefilterEHVO = np.where(Samplecolormap_EHVO >= -100)
    colorbarname = 'HeII EW ($\AA$)'

if CC == 'BI':
    Samplecolormap_parent = parent_BI
    Samplecolormap_EHVO = EHVO_BI
    samplefilterparent = BIbbpar
    samplefilterEHVO = BIbbEHVO
    colorbarname = CC
    
if CC == 'BI_vmax':
    Samplecolormap_parent = parent_BIvmax
    Samplecolormap_EHVO = EHVO_BIvmax
    samplefilterparent = BIvmaxbbpar
    samplefilterEHVO = BIvmaxbbEHVO
    colorbarname = 'BI vmax'
    
if CC == 'BI_vmin':
    Samplecolormap_parent = parent_BIvmin
    Samplecolormap_EHVO = EHVO_BIvmin
    samplefilterparent = BIvminbbpar
    samplefilterEHVO = BIvminbbEHVO
    colorbarname = 'BI vmin'
        
if CC == 'log_HeIIEW':
    Samplecolormap_parent = parent_logHeII
    Samplecolormap_EHVO = EHVO_logHeII
    samplefilterparent = np.where(Samplecolormap_parent)
    samplefilterEHVO = np.where(Samplecolormap_EHVO)
    colorbarname = 'log(HeII EW) ($\AA$)'
    
#Color Map
cm = plt.get_cmap('viridis')
cmap = plt.get_cmap('viridis')

###Histogram
#MBH EHVO
c_both_mbh = np.concatenate([Parent_mbh, EHVO_mbh])
knuthbinMBH = 1.75 * (stats.knuth_bin_width(c_both_mbh))
bin_MBH = np.arange(min(c_both_mbh), max(c_both_mbh), knuthbinMBH)

#Lbol EHVO
c_both_lbol = np.concatenate([Parent_lbol, EHVO_lbol])
knuthbinLbol = 1.5 * (stats.knuth_bin_width(c_both_lbol))
bin_Lbol = np.arange(min(c_both_lbol), max(c_both_lbol), knuthbinLbol)

#Edd EHVO
c_both_edd = np.concatenate([Parent_redd, EHVO_redd])
knuthbinEdd = 1.5 * (stats.knuth_bin_width(c_both_edd))
bin_Edd = np.arange(min(c_both_edd), max(c_both_edd), knuthbinEdd)

#Histogram Weights
weightsEHVOmbh = [np.ones_like(EHVO_mbh)/float(len(EHVO_mbh))]
weightsEHVOlbol = [np.ones_like(EHVO_lbol)/float(len(EHVO_lbol))]
weightsEHVOedd = [np.ones_like(EHVO_redd)/float(len(EHVO_redd))]
weightsParentmbh = [np.ones_like(Parent_mbh)/float(len(Parent_mbh))]
weightsParentlbol = [np.ones_like(Parent_lbol)/float(len(Parent_lbol))]
weightsParentedd = [np.ones_like(Parent_redd)/float(len(Parent_redd))]



fig = plt.figure(figsize=(16.5, 10.5), dpi=500)

gs = plt.GridSpec(3, 4)

#LBOL vs MBH
ax1 = fig.add_subplot(gs[1, 0])

#EDD vs MBH
ax2 = fig.add_subplot(gs[2, 0])

#EDD vs LBOL
ax3 = fig.add_subplot(gs[2, 1])

#MBH Histogram
ax4 = fig.add_subplot(gs[0, 0])

#LBOL Histogram
ax5 = fig.add_subplot(gs[1, 1])

#EDD Histogram
ax6 = fig.add_subplot(gs[2, 2])

#Legend for Histograms
ax7 = fig.add_subplot(gs[0,1])


#VMIN ORIGINAL IS 500
#--------------LBOL vs MBH--------------------
cm = ax1.hexbin(Parent_mbh[samplefilterparent], Parent_lbol[samplefilterparent],  C = Samplecolormap_parent[samplefilterparent], gridsize = 35, cmap = Colorappearance , reduce_C_function = np.median, mincnt = 4, 
                vmin=min(filter(math.isfinite,Samplecolormap_EHVO[samplefilterEHVO])), vmax=max(Samplecolormap_EHVO[samplefilterEHVO]), edgecolor = 'None', zorder= 99)

cbarax = fig.add_axes([-0.03, 0.055, 0.02, 0.93])
cbar = plt.colorbar(cm, cax=cbarax)
cbarax.set_ylabel(colorbarname, rotation = 90, fontname='serif')
cbarax.yaxis.set_ticks_position('left')
cbarax.yaxis.set_label_position('left')

sc = ax1.scatter(EHVO_mbh[samplefilterEHVO], EHVO_lbol[samplefilterEHVO], c = Samplecolormap_EHVO[samplefilterEHVO], zorder = 100, cmap = Colorappearance, edgecolor = 'k', s = 30, vmin=cbar.vmin, vmax=cbar.vmax, label = 'EHVO')
#'BI vmax'

ax1.set_xlim(8.4,10.5)
ax1.set_ylim(46.1,48.1)
#ax1.legend(loc='upper right')

ax1.set_ylabel('log($L_{bol}$/erg s$^{-1}$)', fontname='serif')
ax1.tick_params(top=True, labeltop=False, bottom=True, right = True, labelright = False)

#-------------------EDD vs MBH------------------
cm = ax2.hexbin(Parent_mbh[samplefilterparent], Parent_redd[samplefilterparent],  C = Samplecolormap_parent[samplefilterparent], gridsize = 35, cmap = Colorappearance, reduce_C_function = np.median, mincnt = 4,
                vmin=min(filter(math.isfinite,Samplecolormap_EHVO[samplefilterEHVO])), vmax=max(Samplecolormap_EHVO[samplefilterEHVO]), edgecolor = 'None', zorder= 99)
sc = ax2.scatter(EHVO_mbh[samplefilterEHVO], EHVO_redd[samplefilterEHVO], c = Samplecolormap_EHVO[samplefilterEHVO], zorder = 100, cmap = Colorappearance, edgecolor = 'k', s = 30, vmin=cbar.vmin, vmax=cbar.vmax, label = 'EHVO')
ax2.set_xlabel("log($M_{\mathrm{BH}}/M_{\odot})$", fontname='serif')
ax2.set_xlim(8.4,10.5)
ax2.set_ylim(-1.5,0.5)
ax2.legend(loc='upper right',prop={'size': 9.7})
ax2.set_ylabel('Eddington Ratio (log($L_{bol}$/$L_{Edd}$))',fontname='serif')
ax2.tick_params(top=True, labeltop=False, bottom=True, right = True, labelright = False)

#---------------EDD vs LBOL---------------------
cm = ax3.hexbin(Parent_lbol[samplefilterparent], Parent_redd[samplefilterparent],  C = Samplecolormap_parent[samplefilterparent], gridsize = 35, cmap = Colorappearance, reduce_C_function = np.median, mincnt = 4, 
                vmin=min(filter(math.isfinite,Samplecolormap_EHVO[samplefilterEHVO])), vmax=max(Samplecolormap_EHVO[samplefilterEHVO]), edgecolor = 'None', zorder= 99)
sc = ax3.scatter(EHVO_lbol[samplefilterEHVO], EHVO_redd[samplefilterEHVO], c = Samplecolormap_EHVO[samplefilterEHVO], zorder = 100, cmap = Colorappearance, edgecolor = 'k', s = 30, vmin=cbar.vmin, vmax=cbar.vmax, label = 'EHVO')
ax3.set_xlabel('log($L_{bol}$/erg s$^{-1}$)', fontname='serif')
#Removing yticks for second plot
ax3.set_yticklabels([])
ax3.set_xlim(46,48.5)
ax3.set_ylim(-1.5,0.5)
#ax3.legend(loc='upper right')
ax3.tick_params(top=True, labeltop=False, bottom=True, right = True, labelright = False)

#---------------MBH Histogram---------------------
ax4.set_xticklabels([])
ax4.set_yticklabels([])
ax4.set_xlim(8.4,10.5)
ax4.hist(Parent_mbh, bins = bin_MBH, weights= weightsParentmbh, histtype = 'step', color = 'blue', label = 'Parent')
ax4.hist(EHVO_mbh, bins = bin_MBH, weights = weightsEHVOmbh, histtype = 'step', color = 'red', label='EHVO')
ax4.tick_params(top=True, labeltop=False, bottom=True, right = True, labelright = False)


#---------------LBOL Histogram--------------------
ax5.set_xticklabels([])
ax5.set_yticklabels([])
ax5.hist(Parent_lbol, bins = bin_Lbol, weights = weightsParentlbol, histtype = 'step', color = 'blue', label = 'Parent')
ax5.hist(EHVO_lbol, bins = bin_Lbol, weights = weightsEHVOlbol, histtype = 'step', color = 'red', label='EHVO')
ax5.set_xlim(46,48.5)
#ax5.legend(loc='upper right',prop={'size': 6})
# bbox_to_anchor=(0.87, 1.3)
ax5.tick_params(top=True, labeltop=False, bottom=True, right = True, labelright = False)

#---------------EDD Histogram----------------------
ax6.set_yticklabels([])
ax6.set_xlabel('Eddington Ratio (log($L_{bol}$/$L_{Edd}$))',fontname='serif')
ax6.hist(Parent_redd, bins = bin_Edd, weights = weightsParentedd, histtype = 'step', color = 'blue', label = 'Parent')
ax6.hist(EHVO_redd, bins = bin_Edd, weights = weightsEHVOedd, histtype = 'step', color = 'red', label='EHVO')
ax6.set_xlim(-1.5,0.5)
ax6.tick_params(top=True, labeltop=False, bottom=True, right = True, labelright = False)

#Legend
parent_line = plt.Line2D([0], [0], color='blue', label='Parent')
EHVO_line = plt.Line2D([0], [0], color='red', label='EHVO')
ax7.set_xticks([])
ax7.set_yticks([])
ax7.legend(handles=[parent_line, EHVO_line], loc='lower left', prop={'size': 9.7})
ax7.spines['top'].set_visible(False)
ax7.spines['right'].set_visible(False)
ax7.spines['bottom'].set_visible(False)
ax7.spines['left'].set_visible(False)
#



#plt.subplots_adjust(wspace=0.16, hspace=0.16)
plt.tight_layout()
plt.show()
#filepath = "C:/Users/annam/Desktop/Research/Emission_PhysicalProperties/Plots/CORNERPLOTSV3.pdf"
#plt.savefig(filepath, dpi=400, bbox_inches='tight')
print("--- %s seconds" %(time.time()-start_time))