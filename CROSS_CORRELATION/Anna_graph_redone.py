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

### Color code by sample
#CC = 'CIV_blue'
#CC = 'CIV_EW'
#CC = 'HeII_EW'
CC = 'BI'
#CC = 'BI_vmax'
#CC = 'BI_vmin'
#CC = 'log_HeIIEW'

### map color style
#Colorappearance = 'viridis'
Colorappearance = 'viridis_r'

#Rankines info file PRH selected the good cases             #16 is mbh 17 is lbol 18 is eddr
infoRankineparent = os.getcwd() + "/DR16parent_DR14RankineInfo.csv"
#infoRankineparent = 'https://raw.githubusercontent.com/paolaUWB/DR16Q/master/CROSS_CORRELATION/DR16parent_DR14RankineInfo.csv'

infoRankineEHVO = os.getcwd() + "/DR16EHVO_DR14RankineInfo_wEHVOspeed.csv"
#infoRankineEHVO = "https://raw.githubusercontent.com/paolaUWB/DR16Q/Liliana/CROSS_CORRELATION/DR16EHVO_DR14RankineInfo_wEHVOspeed_vmax_reordered.csv"

RH_parent_16 = os.getcwd() + "/DR16_parent_sample.csv"
#RH_parent_16= 'https://raw.githubusercontent.com/paolaUWB/DR16Q/master/CROSS_CORRELATION/DR16_parent_sample.csv'

RH_DR16_BIspeed_corr = os.getcwd() + "/EHVO_DR16_list_wBIspeed_corrected_depth"

dfRPA = pd.read_csv(infoRankineparent, header=None)
dfRHV = pd.read_csv(infoRankineEHVO, header=0)

if CC == 'CIV_blue':
    col = 5
    specfil_EHVO = np.where(dfRHV[dfRHV.columns[col]].to_numpy() > 500)
    specfil_parent = np.where(dfRPA[dfRPA.columns[col]].to_numpy() > 500)
    
if CC == 'CIV_EW':
    col = 6
    specfil_EHVO = np.where(dfRHV[dfRHV.columns[col]].to_numpy() )
    specfil_parent = np.where(dfRPA[dfRPA.columns[col]].to_numpy() )
    
if CC == 'HeII_EW':
    col = 7
    specfil_EHVO = np.where(dfRHV[dfRHV.columns[col]].to_numpy() )
    specfil_parent = np.where(dfRPA[dfRPA.columns[col]].to_numpy() )
    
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

cm = ax1.hexbin(Parent_mbh[specfil_parent], Parent_lbol[specfil_parent],  C = CC_data_par[specfil_parent], gridsize = 35, cmap = Colorappearance , reduce_C_function = np.median, mincnt = 4, 
                vmin=min(filter(math.isfinite,CC_data_EHVO[specfil_EHVO])), vmax=max(CC_data_EHVO[specfil_EHVO]), edgecolor = 'None', zorder= 99)

cbarax = fig.add_axes([-0.03, 0.055, 0.02, 0.93])
cbar = plt.colorbar(cm, cax=cbarax)
cbarax.set_ylabel(CC, rotation = 90, fontname='serif')
cbarax.yaxis.set_ticks_position('left')
cbarax.yaxis.set_label_position('left')

ax1.scatter(EHVO_mbh[specfil_EHVO], EHVO_lbol[specfil_EHVO], c = CC_data_EHVO[specfil_EHVO], zorder = 100, cmap = Colorappearance, edgecolor = 'k', s = 30, vmin=cbar.vmin, vmax=cbar.vmax, label = 'EHVO')

ax1.set_xlim(8.4,10.5)
ax1.set_ylim(46.1,48.1)
ax1.set_xticklabels([])
ax1.set_ylabel('log($L_{bol}$/erg s$^{-1}$)', fontname='serif')
ax1.tick_params(top=True, labeltop=False, bottom=True, right = True, labelright = False)

    
def hexbin_graph(parent_sample_1, parent_sample_2, EHVO_sample_1, EHVO_sample_2, colorcoded_par, colorcoded_EHVO, position, label, xlim1, xlim2, ylim1, ylim2):
    
    cm = position.hexbin(parent_sample_1[specfil_parent], parent_sample_2[specfil_parent],  C = colorcoded_par[specfil_parent], gridsize = 35, cmap = Colorappearance , reduce_C_function = np.median, mincnt = 4, 
    vmin=min(filter(math.isfinite,colorcoded_EHVO[specfil_EHVO])), vmax=max(colorcoded_EHVO[specfil_EHVO]), edgecolor = 'None', zorder= 99)
    
    cbarax = fig.add_axes([-0.03, 0.055, 0.02, 0.93])
    cbar = plt.colorbar(cm, cax=cbarax)
    cbarax.set_ylabel(CC, rotation = 90, fontname='serif')
    cbarax.yaxis.set_ticks_position('left')
    cbarax.yaxis.set_label_position('left')
        
    position.scatter(EHVO_sample_1[specfil_EHVO], EHVO_sample_2[specfil_EHVO], c = colorcoded_EHVO[specfil_EHVO], zorder = 100, cmap = Colorappearance, edgecolor = 'k', s = 30, vmin=cbar.vmin, vmax=cbar.vmax, label = 'EHVO')
    
    if position == ax2:
        ax2.set_xlabel("log($M_{\mathrm{BH}}/M_{\odot})$", fontname='serif')
    if position == ax3:
        ax3.set_xlabel('log($L_{bol}$/erg s$^{-1}$)', fontname='serif')
        
    position.set_xlim(xlim1,xlim2)
    position.set_ylim(ylim1,ylim2)
    position.set_xticklabels([])
    position.set_ylabel( label, fontname='serif')
    position.tick_params(top=True, labeltop=False, bottom=True, right = True, labelright = False)
    

def histogram_graph(parent_sample, EHVO_sample, bincalc, weights_par, weights_EHVO, position, xlim1, xlim2):
    
    position.set_xticklabels([])
    position.set_yticklabels([])
    position.hist(parent_sample, bins = bincalc, weights = weights_par, histtype = 'step', color = 'blue', label = 'Parent')
    position.hist(EHVO_sample, bins = bincalc, weights = weights_EHVO, histtype = 'step', color = 'red', label='EHVO')
    position.set_xlim(xlim1,xlim2)
    position.tick_params(top=True, labeltop=False, bottom=True, right = True, labelright = False)
    
    
hexbin_graph(Parent_mbh, Parent_lbol, EHVO_mbh, EHVO_lbol, CC_data_par, CC_data_EHVO, ax1, 'log($L_{bol}$/erg s$^{-1}$)', 8.4, 10.5, 46.1, 48.1 )

hexbin_graph(Parent_mbh, Parent_redd, EHVO_mbh, EHVO_redd, CC_data_par, CC_data_EHVO, ax2, 'Eddington Ratio (log($L_{bol}$/$L_{Edd}$))', 8.4, 10.5, -1.5, 0.5)

hexbin_graph(Parent_lbol, Parent_redd, EHVO_lbol, EHVO_redd, CC_data_par, CC_data_EHVO, ax3, 'log($L_{bol}$/erg s$^{-1}$)', 46, 48.5, -1.5, 0.5 )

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