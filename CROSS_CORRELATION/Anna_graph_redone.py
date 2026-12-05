# -*- coding: utf-8 -*-
"""
Created on Wed Nov 25 13:48:30 2026

@author: awjau
"""

import numpy as np
from matplotlib import pyplot as plt
from astropy import stats
import pandas as pd
import os
import math
import time 

### Color code by sample
#CC = 'CIV blue (km/s)'
#CC = 'CIV EW ($\AA$)'
#CC = 'HeII EW ($\AA$)'
#CC = 'BI'
#CC = 'BI_vmax'
#CC = 'BI_vmin'
CC = 'log_HeIIEW'

### map color style
#Colorappearance = 'viridis'
Colorappearance = 'viridis_r'

#Bin multiplier
arbit_mbh = 1.75
arbit_lbol = 1.5
arbit_edd = 1.5

#################################################### DO NOT CHANGE BELOW ###################################################
start_time = time.time()

#Rankines info file PRH selected the good cases             
infoRankineparent = os.getcwd() + "/DR16parent_DR14RankineInfo.csv"
#infoRankineparent = 'https://raw.githubusercontent.com/paolaUWB/DR16Q/master/CROSS_CORRELATION/DR16parent_DR14RankineInfo.csv'

infoRankineEHVO = os.getcwd() + "/DR16EHVO_DR14RankineInfo_wEHVOspeed.csv"
#infoRankineEHVO = "https://raw.githubusercontent.com/paolaUWB/DR16Q/Liliana/CROSS_CORRELATION/DR16EHVO_DR14RankineInfo_wEHVOspeed_vmax_reordered.csv"

dfRPA = pd.read_csv(infoRankineparent, header=None)
dfRHV = pd.read_csv(infoRankineEHVO, header=0)

if CC == 'CIV blue (km/s)':
    col = 5
    specfil_EHVO = np.where(dfRHV[dfRHV.columns[col]].to_numpy() > 500)
    specfil_parent = np.where(dfRPA[dfRPA.columns[col]].to_numpy() > 500)
    
if CC == 'CIV EW ($\AA$)':
    col = 6
    specfil_EHVO = np.where(dfRHV[dfRHV.columns[col]].to_numpy() )
    specfil_parent = np.where(dfRPA[dfRPA.columns[col]].to_numpy() )
    
if CC == 'HeII EW ($\AA$)':
    col = 7
    specfil_EHVO = np.where(dfRHV[dfRHV.columns[col]].to_numpy() > -100)
    specfil_parent = np.where(dfRPA[dfRPA.columns[col]].to_numpy() > -100)
    
if CC == 'BI':
    col = 10
    specfil_EHVO = np.where(dfRHV[dfRHV.columns[col]].to_numpy() > 1)
    specfil_parent = np.where(dfRPA[dfRPA.columns[col]].to_numpy() > 1)
    
if CC == 'BI_vmax':
    col = 11 
    specfil_EHVO = np.where(dfRHV[dfRHV.columns[col]].to_numpy() > 1)
    specfil_parent = np.where(dfRPA[dfRPA.columns[col]].to_numpy() > 1)
    
if CC == "BI_vmin":
    col = 12
    specfil_EHVO = np.where(dfRHV[dfRHV.columns[col]].to_numpy() > 1)
    specfil_parent = np.where(dfRPA[dfRPA.columns[col]].to_numpy() > 1)
    
if CC == 'log_HeIIEW':
    col = 7
    specfil_EHVO = np.where(dfRHV[dfRHV.columns[col]].to_numpy() )
    specfil_parent = np.where(dfRPA[dfRPA.columns[col]].to_numpy() )
    
#Data of interest     
CC_data_par = dfRPA[dfRPA.columns[col]].to_numpy()
CC_data_EHVO = dfRHV[dfRHV.columns[col]].to_numpy()
if CC == 'log_HeIIEW':
    CC_data_par = np.log10(dfRPA[dfRPA.columns[col]].to_numpy())
    CC_data_EHVO = np.log10(dfRHV[dfRHV.columns[col]].to_numpy()) 
    
#Parent Data
Parent_mbh =dfRPA[dfRPA.columns[16]].to_numpy()
Parent_lbol =dfRPA[dfRPA.columns[17]].to_numpy()
Parent_redd =dfRPA[dfRPA.columns[18]].to_numpy()

#EHVO Data
EHVO_mbh =dfRHV[dfRHV.columns[16]].to_numpy()
EHVO_lbol =dfRHV[dfRHV.columns[17]].to_numpy()
EHVO_redd =dfRHV[dfRHV.columns[18]].to_numpy()
  

cm = plt.get_cmap('viridis')
cmap = plt.get_cmap('viridis')

###Histogram Parameters
#MBH EHVO
c_both_mbh = np.concatenate([Parent_mbh, EHVO_mbh])
knuthbinMBH = arbit_mbh * (stats.knuth_bin_width(c_both_mbh))
bin_MBH = np.arange(min(c_both_mbh), max(c_both_mbh), knuthbinMBH)

#Lbol EHVO
c_both_lbol = np.concatenate([Parent_lbol, EHVO_lbol])
knuthbinLbol = arbit_lbol * (stats.knuth_bin_width(c_both_lbol))
bin_Lbol = np.arange(min(c_both_lbol), max(c_both_lbol), knuthbinLbol)

#Edd EHVO
c_both_edd = np.concatenate([Parent_redd, EHVO_redd])
knuthbinEdd = arbit_edd * (stats.knuth_bin_width(c_both_edd))
bin_Edd = np.arange(min(c_both_edd), max(c_both_edd), knuthbinEdd)

#Histogram Weights
weightsEHVOmbh = [np.ones_like(EHVO_mbh)/float(len(EHVO_mbh))]
weightsEHVOlbol = [np.ones_like(EHVO_lbol)/float(len(EHVO_lbol))]
weightsEHVOedd = [np.ones_like(EHVO_redd)/float(len(EHVO_redd))]
weightsParentmbh = [np.ones_like(Parent_mbh)/float(len(Parent_mbh))]
weightsParentlbol = [np.ones_like(Parent_lbol)/float(len(Parent_lbol))]
weightsParentedd = [np.ones_like(Parent_redd)/float(len(Parent_redd))]


#Subplot position
fig = plt.figure(figsize=(16.5, 10.5), dpi=500)
gs = plt.GridSpec(3, 4)
#LBOL vs MBH
ax1 = fig.add_subplot(gs[1, 0]) #left middle
#EDD vs MBH
ax2 = fig.add_subplot(gs[2, 0]) #left bottom
#EDD vs LBOL
ax3 = fig.add_subplot(gs[2, 1]) #middle bottom
#MBH Histogram
ax4 = fig.add_subplot(gs[0, 0]) #left top
#LBOL Histogram
ax5 = fig.add_subplot(gs[1, 1]) #middle middle
#EDD Histogram
ax6 = fig.add_subplot(gs[2, 2]) #right bottom
#Legend for Histograms
ax7 = fig.add_subplot(gs[0,1])


#graph functions   
def hexbin_graph(parent_sample_1, parent_sample_2, EHVO_sample_1, EHVO_sample_2, colorcoded_par, colorcoded_EHVO, position, xlim1, xlim2, ylim1, ylim2):
    cm = position.hexbin(parent_sample_1[specfil_parent], parent_sample_2[specfil_parent],  C = colorcoded_par[specfil_parent], gridsize = 35, cmap = Colorappearance , reduce_C_function = np.median, mincnt = 4, 
                         vmin=min(filter(math.isfinite,colorcoded_EHVO[specfil_EHVO])), vmax=max(colorcoded_EHVO[specfil_EHVO]), edgecolor = 'None', zorder= 99)
    cbarax = fig.add_axes([-0.03, 0.055, 0.02, 0.93])
    cbar = plt.colorbar(cm, cax=cbarax)
    cbarax.set_ylabel(CC, rotation = 90, fontname='serif')
    cbarax.yaxis.set_ticks_position('left')
    cbarax.yaxis.set_label_position('left')        
    position.scatter(EHVO_sample_1[specfil_EHVO], EHVO_sample_2[specfil_EHVO], c = colorcoded_EHVO[specfil_EHVO], zorder = 100, cmap = Colorappearance, edgecolor = 'k', s = 30, vmin=cbar.vmin, vmax=cbar.vmax, label = 'EHVO')
    position.set_xlim(xlim1,xlim2)
    position.set_ylim(ylim1,ylim2)
    position.tick_params(top=True, labeltop=False, bottom=True, right = True, labelright = False)
    if position == ax1: #left middle
        ax1.set_ylabel('log($L_{bol}$/erg s$^{-1}$)', fontname='serif')
        ax1.set_xticklabels([])
    if position == ax2: #left bottom
        ax2.set_xlabel("log($M_{\mathrm{BH}}/M_{\odot})$", fontname='serif')
        ax2.set_ylabel( 'Eddington Ratio (log($L_{bol}$/$L_{Edd}$))', fontname='serif')
        ax2.legend(loc='upper right',prop={'size': 9.7})
    if position == ax3: #middle bottom
        ax3.set_xlabel('log($L_{bol}$/erg s$^{-1}$)', fontname='serif')
        ax3.set_yticklabels([])

def histogram_graph(parent_sample, EHVO_sample, bincalc, weights_par, weights_EHVO, position, xlim1, xlim2):
    position.hist(parent_sample, bins = bincalc, weights = weights_par, histtype = 'step', color = 'blue', label = 'Parent')
    position.hist(EHVO_sample, bins = bincalc, weights = weights_EHVO, histtype = 'step', color = 'red', label='EHVO')
    position.set_yticklabels([])
    position.set_xlim(xlim1,xlim2)
    position.tick_params(top=True, labeltop=False, bottom=True, right = True, labelright = False)
    if position == ax6: #right bottom
        ax6.set_xlabel('Eddington Ratio (log($L_{bol}$/$L_{Edd}$))',fontname='serif') 
    else:
       position.set_xticklabels([]) 

#HEXBIN AND COLORCODED GRAPHS
#            hex data 1| hex data 2 | dot data1| dot data2|  color coded data | position|graph x limit | graph y limit
hexbin_graph(Parent_mbh, Parent_lbol, EHVO_mbh, EHVO_lbol, CC_data_par, CC_data_EHVO, ax1, 8.4, 10.5, 46.1, 48.1 )
hexbin_graph(Parent_mbh, Parent_redd, EHVO_mbh, EHVO_redd, CC_data_par, CC_data_EHVO, ax2, 8.4, 10.5, -1.5, 0.5)
hexbin_graph(Parent_lbol, Parent_redd, EHVO_lbol, EHVO_redd, CC_data_par, CC_data_EHVO, ax3, 46, 48.5, -1.5, 0.5 )

#HISTOGRAM GRAPHS
#              parent data| EHVO data|histogram bin| histogram weights |position| graph x limit 
histogram_graph(Parent_mbh, EHVO_mbh, bin_MBH, weightsParentmbh ,weightsEHVOmbh , ax4, 8.4, 10.5 )
histogram_graph(Parent_lbol, EHVO_lbol, bin_Lbol, weightsParentlbol ,weightsEHVOlbol , ax5, 46, 48.5)
histogram_graph(Parent_redd, EHVO_redd, bin_Edd, weightsParentedd ,weightsEHVOedd , ax6, -1.5, 0.5)

parent_line = plt.Line2D([0], [0], color='blue', label='Parent')
EHVO_line = plt.Line2D([0], [0], color='red', label='EHVO')
ax7.set_xticks([])
ax7.set_yticks([])
ax7.legend(handles=[parent_line, EHVO_line], loc='lower left', prop={'size': 9.7})
ax7.spines['top'].set_visible(False)
ax7.spines['right'].set_visible(False)
ax7.spines['bottom'].set_visible(False)
ax7.spines['left'].set_visible(False)

plt.tight_layout()
plt.show()
print("--- %s seconds" %(time.time()-start_time))