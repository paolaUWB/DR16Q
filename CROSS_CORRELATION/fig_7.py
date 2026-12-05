# -*- coding: utf-8 -*-
"""
Created on Fri Dec  4 18:53:23 2026

@author: awjau
"""

import numpy as np
from matplotlib import pyplot as plt
#from astropy import stats
import pandas as pd
import os
import math

#Display graphs?
x_axis = 'mbh'
#x_axis = 'lbol'
#x_axis = 'edd'

#y_axis = 'mbh'
#y_axis = 'lbol'
y_axis = 'edd'

### map color style
#Colorappearance = 'viridis'
Colorappearance = 'viridis_r'


#Rankines info file PRH selected the good cases             
infoRankineparent = os.getcwd() + "/DR16parent_DR14RankineInfo.csv"
#infoRankineparent = 'https://raw.githubusercontent.com/paolaUWB/DR16Q/master/CROSS_CORRELATION/DR16parent_DR14RankineInfo.csv'

infoRankineEHVO = os.getcwd() + "/DR16EHVO_DR14RankineInfo_wEHVOspeed.csv"
#infoRankineEHVO = "https://raw.githubusercontent.com/paolaUWB/DR16Q/Liliana/CROSS_CORRELATION/DR16EHVO_DR14RankineInfo_wEHVOspeed_vmax_reordered.csv"

dfRPA = pd.read_csv(infoRankineparent, header=None)
dfRHV = pd.read_csv(infoRankineEHVO, header=0)


#Data of interest     
CC_data_par = np.log10(dfRPA[dfRPA.columns[7]].to_numpy())
CC_data_EHVO = np.log10(dfRHV[dfRHV.columns[7]].to_numpy())
specfil_EHVO = np.where(dfRHV[dfRHV.columns[7]].to_numpy() > -100)
specfil_parent = np.where(dfRPA[dfRPA.columns[7]].to_numpy() > -100)

#Parent Data
Parent_mbh =dfRPA[dfRPA.columns[16]].to_numpy()
Parent_lbol =dfRPA[dfRPA.columns[17]].to_numpy()
Parent_redd =dfRPA[dfRPA.columns[18]].to_numpy()

#EHVO Data
EHVO_mbh =dfRHV[dfRHV.columns[16]].to_numpy()
EHVO_lbol =dfRHV[dfRHV.columns[17]].to_numpy()
EHVO_redd =dfRHV[dfRHV.columns[18]].to_numpy()

fig = plt.figure(figsize=(16.5, 10.5), dpi=500)
ax = fig.add_subplot(111)

def hexbin_graph(parent_sample_1, parent_sample_2, EHVO_sample_1, EHVO_sample_2, colorcoded_par, colorcoded_EHVO):
    cm = ax.hexbin(parent_sample_1[specfil_parent], parent_sample_2[specfil_parent],  C = colorcoded_par[specfil_parent], gridsize = 35, cmap = Colorappearance , reduce_C_function = np.median, mincnt = 4, 
                         vmin=min(filter(math.isfinite,colorcoded_EHVO[specfil_EHVO])), vmax=max(colorcoded_EHVO[specfil_EHVO]), edgecolor = 'None', zorder= 99)
    cbarax = fig.add_axes([0.03, 0.055, 0.02, 0.93])
    cbar = plt.colorbar(cm, cax=cbarax)
    cbarax.set_ylabel('log( HeII EW ($\AA$) )', rotation = 90, fontname='serif', fontsize = 15)
    cbarax.yaxis.set_ticks_position('left')
    cbarax.yaxis.set_label_position('left')        
    ax.scatter(EHVO_sample_1[specfil_EHVO], EHVO_sample_2[specfil_EHVO], c = colorcoded_EHVO[specfil_EHVO], zorder = 100, cmap = Colorappearance, edgecolor = 'k', s = 100, vmin=cbar.vmin, vmax=cbar.vmax, label = 'EHVO')
    plt.tick_params(top=True, labeltop=False, bottom=True, right = True, labelright = False, labelsize = 15)
    ax.tick_params(labelsize = 15)
    if np.all(parent_sample_1 == Parent_mbh):
        ax.set_xlabel("log($M_{\mathrm{BH}}/M_{\odot})$", fontname='serif', fontsize = 20)
    if np.all(parent_sample_1 == Parent_lbol):
        ax.set_xlabel("log($L_{bol}$/erg s$^{-1}$)", fontname='serif', fontsize = 20)
    if np.all(parent_sample_1 == Parent_redd):
        ax.set_xlabel("Eddington Ratio (log($L_{bol}$/$L_{Edd}$))", fontname='serif', fontsize = 20)
    if np.all(parent_sample_2 == Parent_mbh):
        ax.set_ylabel("log($M_{\mathrm{BH}}/M_{\odot})$", fontname='serif', fontsize = 20)
    if np.all(parent_sample_2 == Parent_lbol):
        ax.set_ylabel("log($L_{bol}$/erg s$^{-1}$)", fontname='serif', fontsize = 20)
    if np.all(parent_sample_2 == Parent_redd):
        ax.set_ylabel("Eddington Ratio (log($L_{bol}$/$L_{Edd}$))", fontname='serif', fontsize = 20)



if x_axis == 'mbh' and y_axis == 'lbol':
    hexbin_graph(Parent_mbh, Parent_lbol, EHVO_mbh, EHVO_lbol,CC_data_par, CC_data_EHVO) 
if x_axis == 'mbh' and y_axis == 'edd':
    hexbin_graph(Parent_mbh, Parent_redd, EHVO_mbh, EHVO_redd,CC_data_par, CC_data_EHVO) 
if x_axis == 'lbol' and y_axis == 'mbh':
    hexbin_graph(Parent_lbol, Parent_mbh, EHVO_lbol, EHVO_mbh,CC_data_par, CC_data_EHVO) 
if x_axis == 'lbol' and y_axis == 'edd':
    hexbin_graph(Parent_lbol, Parent_redd, EHVO_lbol, EHVO_redd,CC_data_par, CC_data_EHVO) 
if x_axis == 'edd' and y_axis == 'mbh':
    hexbin_graph(Parent_redd, Parent_mbh, EHVO_redd, EHVO_mbh,CC_data_par, CC_data_EHVO) 
if x_axis == 'edd' and y_axis == 'lbol':
    hexbin_graph(Parent_redd, Parent_mbh, EHVO_redd, EHVO_mbh,CC_data_par, CC_data_EHVO)
    
plt.show()

if x_axis == y_axis:
    print("this wont run, ensure x and y axis data do not match")