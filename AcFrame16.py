#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Dec 22 10:59:27 2024


04/17/26
  in the prevous versions a complement to fhi had been calculated in tcMake,
  which lead to inconsistent handling of all cases. fhi now only depends on the
  coordinates of centerpoints a and c


@author: jhumt

AcDesign allows to generate an aircraft fuselage or a boat hull in FreeCAD

 This file is part of AcDesign

     AcDesign is free software: you can redistribute it and/or modify
     it under the terms of the GNU General Public License as published by the
     Free Software Foundation, either version 3 of the License or any later
     version.

     AcDesign is distributed in the hope that it will be useful,
     but WITHOUT ANY WARRANTY; without even the implied warranty of
     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
     GNU General Public License for more details.

     You should have received a copy of the GNU General Public License along
     with AcDesign.  If not, see <http://www.gnu.org/licenses/>.

 Copyright 2024-2026 Juergen Humt
"""
# from matplotlib import *
from math import floor, sin, cos, asin, acos, atan2, pi
import matplotlib.pyplot as plt
import matplotlib.patches as mpc
import numpy as np
import copy
from numpy.linalg import norm
from utilPY import atan36
import _pickle as pickle
import AcGlobal 
from AcCntr import Circle

global jCnvs


def mkAcDat(tmpDat, jFr):
  # routine to prepare frame and contour data for further use
    acDat=[]
    # if jFr < 0 the contour data are read
    if (jFr > 0) and not jFr==int(tmpDat[0]):
      print('No Frame number error' + str(jFr))
      
    nDat = 0    
    for itm in tmpDat:
      if itm.find(",") >= 0:
        nxtItm=[] 
        nItm=itm.split(",")
        for nI in nItm:
          nI=nI.strip()
          try:
            nI=float(nI)    
          except ValueError:
            print(nI)
        
          nxtItm.append(nI)     
      else:
        if float==type(itm):
          nxtItm=float(itm)
        else:
          nxtItm = itm
      
      acDat.append(nxtItm)

    # if acDat[3] < 0 this is a pre programmed shape, do not override  
    if jFr > 0:
      nDat = (len(tmpDat) - 5) 
      if list==type(acDat[3]):
         aTmp = acDat[3][0]
         acDat[3][0]==-99999
      else:
         acDat[3]= -88888
         
        
    return acDat



def inpLnTkn(inpLine): 
    inpLine = inpLine.strip('; \n')
    tmpDat = inpLine.split(";")
    return tmpDat



def readFrmData(fName, rdCntr= False):
    fName = fName + '.csv'  
    inpF = open(fName,'r')
      
    acFrms=[]
    jFr =0
    cntrData=[]
    # if rdContour = False the sequence below simply skips 
    # all input lines wich do not begin with an integer or
    # the keyword dfCntr
    while True:
      inpLine = inpF.readline()
      if not inpLine or (len(inpLine) < 2):
        break
    
      sT= inpLine[0] 
      try:
        j=int(sT)
      except ValueError:
        tmpDt=inpLnTkn(inpLine)
        if rdCntr and ('dfCntr'==tmpDt[0]):
          j=1; jEnd= len(tmpDt)
          cDir = tmpDt[1]
          cDat = mkAcDat(tmpDt[2:jEnd], -1)
          cntrDat=[]
          cntrDat.append(cDir)
          for cD in cDat:
            if str==type(cD[-2]):
              jE = -2
            else:
              jE = -1
            dtAr = []  
            for j in range(0,len(cD)+jE):
              dtAr.append(cD[j])
              
            infAr = []
            if 'dmy'==cD[-1][0:3]:
              infAr.append('xxx')
              infAr.append('dmy')  
            elif ('sp'==cD[-1]):
                pass
            elif ('ln'==cD[-1]) and (-1==jE):
              infAr.append('True')
              infAr.append(cD[-1])
            else:
              infAr = [cD[-2],cD[-1]]  
            print(cD[-1])  
            cSeg= [dtAr, infAr]
            cntrDat.append(cSeg)
            
          cntrData.append(cntrDat)
      else:
        break
      
    # the list is empty, if there are no contours in the file
    if rdCntr:
        return cntrData
    
    jFr =0
    while True:
      jFr +=1
      tmpDt = inpLnTkn(inpLine)
      acDat = mkAcDat(tmpDt, jFr) 
      acFrms.append(AcFrame(fName,acDat))
      # acFrms[0].prnFrm()
      inpLine = inpF.readline()
      if not inpLine or (len(inpLine) < 2):
        break
        
    return acFrms




# https://www.youtube.com/watch?v=gQmiqmxJMtA -> Unreal Engine 5
class AcFrame:
  partDsgn = "Frame"  # Class attribute
  global n_, yz_, hb_, ns_, jc9
  n_  =  0
  yz_ =  1
  hb_ =  2
  ns_ =  3

  # jc9 =  9999 
  
  acg = None  # instance of AcGlobal
  acc = None
  
  global mdlType, prvAlfR


  def mk36(self,alfX):
    while alfX > 360:
      alfX-=360
    return alfX    

  
  def quad36(self,alfX):
  # reduce alfX to 0 <= alfX <= 360 and 
  # find quadrant in which alfX is lying
  #
    alfX = self.mk36(alfX)
      
    jQ = floor(alfX // 90 + 1)
    
    # 
    if jQ > 4:
       jQ-=1 
    return jQ


  def lrChk(self,alfS,alfE,seq2,jF):
    if 'l'==seq2[jF-1]:     
      tht1 = alfS
      tht2 = alfE - alfS
      if tht2 < 0:
          tht2 = 360 + tht2
          
    if 'r'==seq2[jF-1]:
      tht1 = alfE  
      tht2 = alfS - alfE
      if tht2 < 0:
         tht2 = 360 + tht2
         
    return tht1, tht2

     
  def circ36(self,fsgX,seq2,jF):
  # sweep angle for the
  # matplotlib arc function. matplotlib arc plots circle 
  # segments only in the counter clockwise (CCW) sense, so
  # the start angle has to be selected accordingly. a special 
  # case is a transition from fourth quadrant to the first 
  # one, where the difference to 360 has to be added to the
  # angle in the first quadrant.
  # input
  #   fsgX   circle to be plotted
  #   seq2   description sequence for the currtently 
  #          processed arc triple, i.e. the tc arc
  #
  # for r sections the direction is always towards decreasing 
  # angle values. r ->  dAlf = alf2 - alf1 < 0
  
    jQS = self.quad36(fsgX['alfS'])
    jQE = self.quad36(fsgX['alfE'])
    
    tht1, tht2 = self.lrChk(fsgX['alfS'],fsgX['alfE'],seq2,jF)      
    
    if 'tc'==fsgX['sTyp']:
      tht2 = fsgX['bta2']
    else:  
      if jQE > jQS:
        tht2 = 360 - fsgX['alfE'] + fsgX['alfS']

    return tht1, tht2  


# ================
 
  def arcClc(self, gamS, gamE, fsgX, seq2, jPos, Ce, Rb):
    # arcClc calculates the start angles of the arcs for one 
    # arc triple  a,b,c and the arclength. 
    # 
    # input
    # gamEa, gamSc   angle of vector from b to a and c
    # seq            directional description of triple
    # jPos           my be 1 or 3, it is the number of
    #                the segement in the triple that is
    #                currently processed
    # Rb             radius of b
    # 
      

    # below, the start position for plotting, t1, and 
    #        
    if jPos < 1:
      gamS_ = gamS  
      # b touches a on the far side only, if b is larger than a. Otherwise b lies
      # inside of a and the touching point is in the direction of the center of b
      if (seq2[0]==seq2[1]) and (Rb > fsgX['r']):
         gamE_ = self.mk36(gamE + Ce*180)
      else:
         gamE_ = gamE
        
    else:
      gamE_ = gamE  
      # if two description characters are equal the arc segment
      # starts on the far side of a/c seen from b, if b is larger than c
      if (seq2[1]==seq2[2]) and (Rb > fsgX['r']):
          gamS_ = self.mk36(gamS + Ce*180)
          print('#### %s' % (seq2))            
      else:
          gamS_ = gamS


    jQs = self.quad36(gamS_)
    jQe = self.quad36(gamE_)      
    # jQs, gamS = self.quad36(self,gamS)
    # jQe, gamE = self.quad36(self,gamE)


    if 'l'==seq2[jPos]:  
      t1s = gamS_
    if 'r'==seq2[jPos]:  
      t1s = gamE_  
        
    # below the arc length for plotting is calculated
    if not jQe==jQs:  
      if 'l'==seq2[jPos]:  
        # t1s = gamS_         
        if gamS_ > gamE_:
          bta2 = 360  + gamE_ - gamS_
        else:          
          bta2 = abs(gamE_ - gamS_)
          
      if 'r'==seq2[jPos]:
        # t1s = gamE_ 
        if gamS_ < gamE_:
          bta2 = 360  - gamE_ + gamS_
        else:          
          bta2 = abs(gamE_ - gamS_)
    else:           
          bta2 = abs(gamE_ - gamS_)


    return t1s, bta2, gamE_, gamS_, jQs, jQe


  def tcMake(self,fsg1,fsg2,fsg3,alfRbd,mR=1):    
    # generates inner and outer tangent circles. 
    # If Rb > 0 the angle of sector b is calculated.
    # If Rb < 0 the angle of sector b has to be 
    # prescribed and the radius Rb is calculated
    #
    # input:
    #   Ya,Za,Yc,Zc coordinates of centers of circles a and c
    #   Ra,Rb,Rc  radii of circles a, b and c
    #   alfRbd    angle at center of b 
    #
    
      Ya=fsg1['y']; Za=fsg1['z']; Yc=fsg3['y']; Zc=fsg3['z']
      Ra= fsg1['r']; Rb=fsg2['r']; Rc= fsg3['r']
      seq=fsg2['seq']
    
      dmy=-1.0; dms = 'xxx'
      # find coordinates of center of b first calculate
      # distance a - c
      dY = (Yc-Ya); dZ = (Zc-Za)
      d= norm(np.array([dZ,dY]));
      fsg2['d']=d
      
      # the angle between d and the y(positive to the right) axis is fhi = atan(dZ/dY)
      fhi = atan36(dZ,dY)
      # two equal consecutive seq characters indicate, that the radius
      # passes the origin of the circle and ends on the opposite side
      # in which chase 180° must be added to the respective angle
      if (seq[0]==seq[1]): 
        Ca = -1.0;
      else: Ca = 1.0;
      
      if (seq[1]==seq[2]): 
        Cc = -1.0;
      else: Cc = 1.0;
      
      if alfRbd > 0:
        # Rb < 0 would indicate that the angle of the connecting arc is given, see below 

        # if Rc > Rb the cosine formula would return the complement of the
        # included angel, i.e. 180 - alfa, to avoid this Cd is set to -1.0
        
        rmin=1.0e12
        jChk = -1
        if jChk > 0:
          # check for non feasible values
          if ('lrr'==seq) or ('rll'==seq):
            if Rc > Ra:
              rmin= 0.5*(d + Rc -Ra)
            else:
              rmin= 0.5*(d - Rc + Ra)
              
            if Rb < rmin:
              print(f"no solution in tcMake, Rb to samll for cases lrr and rll, Rmin= {rmin:7.2f}")
              return dmy, dmy, dmy, dmy, dmy, dmy, dmy, dmy, dmy, dmy, dmy, dms, dmy, dmy, dmy
               
          if ('lrl'==seq) or ('rlr'==seq):
            rmin= 0.5*(d - Rc -Ra)
                   
            if Rb < rmin:
              print(f"no solution in tcMake, Rb to samll for cases lrl and rlr, Rmin= {rmin:7.2f}")
              return dmy, dmy, dmy
                  
      # it is planned to offer the possibility, that the angle of the connecting arc is given 
      # and the radius is calculated        
        alfRb = np.deg2rad(alfRbd)
        cosAlb = cos(alfRb);
        # possible radii are being calculated, usually the smaller one will be used
        Rb1=  (Ra - Ra*cosAlb + ((cosAlb - 1)*(Ra**2*cosAlb + Ra**2 + Cc**2*Rc**2 - 2*d**2 + Cc**2*Rc**2*cosAlb - 2*Cc*Ra*Rc - 2*Cc*Ra*Rc*cosAlb))**(1/2) + Cc*Rc - Cc*Rc*cosAlb)/(2*(cosAlb - 1));
        Rb2= -(Ra*cosAlb - Ra + ((cosAlb - 1)*(Ra**2*cosAlb + Ra**2 + Cc**2*Rc**2 - 2*d**2 + Cc**2*Rc**2*cosAlb - 2*Cc*Ra*Rc - 2*Cc*Ra*Rc*cosAlb))**(1/2) - Cc*Rc + Cc*Rc*cosAlb)/(2*(cosAlb - 1));
        
        print(f"alB  {alfRbd:5.2f}     Ra {Ra:8.2f}   Rb {Rb:8.2f}   Rc {Rc:8.2f}   d {d:8.2f}");
        print(f"Rb1 {Rb1:7.2f}    Rb2  {Rb2:7.2f}\n");
        if mR > 0:    
          Rb = Rb1
        else:
          Rb = Rb2
          
        if (Rc > Rb):
          Cd =-1.0
        else:
          Cd = 1.0
      
          
        cosRa = ((Rb + Cc*Rc)**2 - ((Rb + Ca*Ra)**2 + d**2))/(-2*(Rb + Ca*Ra)*d);
        if abs(cosRa.imag/cosRa.real) > 1.0e-4:
          print("ERROR in tcMake, imaginary cosine")
          return dmy, dmy, dmy
                  
                  
      else:
        # the complement only occurs if b and c turn in the same direction (Cc = -1),
        # otherwise Rb + Cc*Rc is always positive
        if (Rc > Rb) and (Cc < 0):
          Cd =-1.0
        else:
          Cd = 1.0
      
        
      # rbc= Rb+Cc*Rc; rab= Ca*Ra+Rb;
        try:
          cosRa = ((Rb + Cc*Rc)**2 - ((Rb + Ca*Ra)**2 + d**2))/(-2*(Rb + Ca*Ra)*d);
          cosRb = (d**2 - ((Rb + Ca*Ra)**2 + (Rb + Cc*Rc)**2))/(-2*(Rb + Ca*Ra)*(Rb + Cc*Rc));
          cosRc = ((Rb + Ca*Ra)**2 - (d**2 + (Rb + Cc*Rc)**2))/(-2*Cd*d*(Rb + Cc*Rc));
  
          alfRa = acos(cosRa);
          alfRb = acos(cosRb);
          alfRc = acos(cosRc);
        except ValueError:
          print('no solution for angles in tcMake')
          return dmy, dmy, dmy
  
        
        # calculate center point of Rb. The signs of Ca and Cc turn the angle
        # alfaR the right way round, Ce places center point to the right/left
        #  of the diagonal Cd
        if 'r'==seq[1]: Ce = -1.0
        else: Ce = 1.0
        
        fhid = np.rad2deg(fhi);
        fsg2['fhi']=fhid
        fhiA = fhi + Ce*Cd*alfRa; fhiAd = np.rad2deg(fhiA);
        fhiC = fhi - Ce*Cd*alfRc; fhiCd = np.rad2deg(fhiC)
        
        if seq[0]==seq[1]:
          gamEa= self.mk36(np.rad2deg(fhiA - pi))
        else:
          gamEa= self.mk36(fhiAd)
        
        if seq[1]==seq[2]:
          gamSc= self.mk36(np.rad2deg(fhiC - pi))
        else:
          gamSc= self.mk36(fhiCd)
          
          
        Yrb=  (Rb+Ca*Ra)*cos(fhiA) + Ya;
        Zrb=  (Rb+Ca*Ra)*sin(fhiA) + Za;
  

        fsg2['bta2']= np.rad2deg(alfRb)
        fsg2['y']=Yrb; fsg2['z']=Zrb        
        fsg2['vC']=np.array([Yrb, Zrb])
        
        # vectors from a to b and from c to b are calculated
        Vba  = np.array([(Yrb - Ya),(Zrb - Za)])   
        Vbc  = np.array([(Yrb - Yc),(Zrb - Zc)])
        
        # atan36 expects the abscissa value (x) in second place
        gamEa_  = np.rad2deg(atan36(Vba[1],Vba[0]))  # end angle of segment before b
        gamSc_  = np.rad2deg(atan36(Vbc[1],Vbc[0]))  # start angle of segment after b

        # t1s, bta2, gamEa_, gamSc_, jQs, jQe
        t1, bta2, gamEa, gamSc, jQs1, jQe1 = self.arcClc(fsg1['alfS'], gamEa_, fsg1, fsg2['seq'], 0, Ce, Rb)
        fsg1['alft1']=self.mk36(t1); fsg1['bta2']=self.mk36(bta2); fsg1['alfE']=self.mk36(gamEa); fsg1['alfS']=self.mk36(gamSc)

        t1, bta2, gamEa, gamSc, jQs3, jQe3 = self.arcClc(gamSc_, fsg3['alfE'], fsg3, fsg2['seq'], 2, Ce, Rb)
        fsg3['alft1']=self.mk36(t1)     ; fsg3['bta2']=self.mk36(bta2); fsg3['alfS']=self.mk36(gamSc); 
        
        # start angle for plotting segment b. It is plotted counter clockwise, i.e.
        # from its end at c if it turns right. The radius of b in the touching point
        # has the same direction as the radius of a/c, if both turn in the same
        # direction, otherwise the opposite one
        if 'r'==seq[1]:
          alfX = fsg3['alfS']; sEq = (seq[1]==seq[2])
        else:
          alfX = fsg1['alfE']; sEq = (seq[0]==seq[1])
        if not sEq:
          alfX += 180
        fsg2['alft1'] = alfX % 360

        fsg2['alfS']=fsg1['alfE']        
        fsg2['alfE']=fsg3['alfS']
        
        jP= -1           
        if jP > 0:     
          print('        t1      bta2    gamS          gamSE')
          print(f"1 -- {fsg1['alft1']:7.2f}   {fsg1['bta2']:7.2f}   {fsg1['alfS']:7.2f}   {fsg1['alfE']:7.2f}")
          print(f"2 -- {fsg2['alft1']:7.2f}   {fsg2['bta2']:7.2f}   {fsg2['alfS']:7.2f}   {fsg2['alfE']:7.2f}")
          print(f"3 -- {fsg3['alft1']:7.2f}   {fsg3['bta2']:7.2f}   {fsg3['alfS']:7.2f}   {fsg3['alfE']:7.2f}")
  
        return fsg1, fsg2, fsg3


  def sclFrm(self, frmsIn):
      
    acc = self.acg.getAcc()
    frmsD_=[]
    if self.xfStn[0] < -1.0e10:
      frmsD_.append(frmsIn)
      vF=np.array([0.0,0.0])
      self.vF_.append(vF)      
    else:
      scYZ={}
      for x in self.xfStn:
        frmsD = copy.deepcopy(frmsIn)
        
        rVal = acc.get3(x)
        
        y=rVal[0]; zu=rVal[1];  zl=rVal[2]; 
        vF=np.array([x,zl])
        self.vF_.append(vF)
        scYZ['y'] = 2*y/self.hb['b']
        scYZ['z'] = (zu-zl)/self.hb['h']
        # frmsX = []
        for m in range(1,len(frmsD)):
          fSg = frmsD[m]  
          if not fSg['scR']=='n':
            fSg['r'] = scYZ[fSg['scR']]*fSg['r']
          fSg['y']= scYZ['y']*fSg['y']; fSg['z']= scYZ['z']*fSg['z']
          fSg['vC'][0] = fSg['y']; fSg['vC'][1] = fSg['z']

        frmsD_.append(frmsD)    

    k=0
    return frmsD_  


# =================  

  def __init__(self, fName, acData, kProc = 1, mdlTyp=None):
      
   self.acg = AcGlobal.AcGlobal()
      
   if kProc > 0:
     if None==mdlTyp: 
       mdlType = 'aircraft'
     else:
       mdlType = mdlTyp
       
    
      
     self.jFr = int(acData[n_])  # Instance attribute
     self.yz = {"y": float(acData[yz_][0]), "z": float(acData[yz_][1])}  # Instance attribute
     self.hb = {"h": float(acData[hb_][0]), "b": float(acData[hb_][1])}  #
     self.scf = acData[ns_]      # scaling factor
     self.xfStn = []
     self.vF_ = []
     # print('x  ' + str(self.yz['x']))
     
     # prvAlfR saves the angle of the previous radius 
     # vector. It is usually 90° for the first segment,
     # since the frame starts from the z axis

          
     # frame segments. Here frmsInp[0] is created, which is
     # a dummy segement, the value is set equal to frmsInp[1] below
     jK=0
     frmsInp=[]
     
     frSegD={}
     frmsInp.append(frSegD)
     
     self.sTypList=[]
     self.nSeg = int((len(acData)-5)/2)
     
     jOffs=0
     for k in range(self.nSeg):
       jK=2*k + jOffs
       lenSt = len(acData[1])
       if lenSt > 2:
         self.xfStn=acData[1][2:lenSt]
         print(self.xfStn)
       else:
         self.xfStn=[-2.0e10]
       
       a4k = acData[4+jK]
       a4k1 = acData[4+jK + 1]
       scR = a4k1[-1]

       if str==type(a4k1[-1]) and ('sw' in a4k1[-1]):
          # jOffs+=1
          self.nSeg-=1
          pass
       else:
            
         frSegD={"r": acData[4+jK][0], "alfS":acData[4+jK][1], "alfE":float(acData[4+jK][1]), "y":float(acData[4+jK+1][0] - self.yz['y']), "z":float(acData[4+jK+1][1]-self.yz['z']), "sTyp":acData[4+jK+1][2], "vC": np.array([0, 0]), "vF": np.array([0, 0]), "vS": np.array([0, 0]), "vE": np.array([0, 0]), "alft1": 0.0, "bta2": float(0.0), "fhi": float(0.0),  "scR": scR, "dIr": 0, "d":0}; 
         
         frSegD["vC"]=np.array([frSegD["y"],frSegD["z"]])
         
         if len(acData[4+jK]) > 2:
             frSegD['alfE']= float(acData[4+jK][2])
         else:
             frSegD['alfE']= -1.0

         if len(frSegD['sTyp']) > 2:
             frSegD['seq'] = frSegD['sTyp'][2:5]
         else:
             frSegD['seq'] = "---"          

         frSegD['sTyp']= frSegD['sTyp'][0:2]      

         frmsInp.append(frSegD)

       # k+  
         
     # the z coordinate of the first arc is modified such that
     # it starts at the upper end of the bounding box
     frmsInp[1]['z']=self.hb['h'] - frmsInp[1]['r'] - self.yz['z']
     frmsInp[1]['vC']=np.array([frmsInp[1]['y'],frmsInp[1]['z']])
     # frmsInp[0] is a dummy value, used to allwo setting alfE value
     # of segment 1 in the standard loop
     frmsInp[0]=frmsInp[1]
     frmsInp[0]['alfE']=frmsInp[1]['alfS']

     
     # last data entry is number of section with maximum b 
     acTmp= int(acData[len(acData)-1])
     self.nMaxB = acTmp-1
     # self.prnFrm()  
     
     
     if kProc > 0:
       # most common case, frame starts from the top
       # frmsInp[0] is a dummy segment which allows
       # to calculate all segments in the same loop
       # it is used to start the calculation
       kFr = self.nSeg
       # the first and last segment are processed in the loop below
       for jFr in range(-2):
           fsg0= frmsInp[kFr-1]
           fsg1= frmsInp[kFr]

           # sTyp=fc means that center point and radius are 
           # prescribed, thus do not have to be calculated
           if 'fc'==fsg1['sTyp']:
             fsg1['alfS']=fsg0['alfE']
             if abs(fsg1['y']) < 1.0e-5:
               fsg1['y'] = 0

             # the first segement is made to touch the upper/lower
             # end of the box h,b around the frame. The use of r
             # in this step is inconsistent, since later r points
             # towards vE, while here it points towards the start
             # of the circle segment for the upper one
          
           # fsg1['vE'] = np.array([fsg1['y'],hZtmp])
           fsg1['vE']=np.array([0.0, 0.0])           
           yR = sin(np.deg2rad(fsg1['alfS']))
           zR = cos(np.deg2rad(fsg1['alfS']))           
           fsg1['vR'] = np.array([yR,zR])
           # vS calculation is only valid for the first section but for the
           # last one it will be overwritten anyway
           fsg1['vS'] = fsg1['vC'] + fsg1['r']*fsg1['vR']
           kFr = 1 
       
       # scale frame here   
       frmsD_ = self.sclFrm(frmsInp)

 
       for frmsD in frmsD_: 
         jFr=1; n=len(frmsD); n__=self.nSeg
         while jFr < self.nSeg:  
           fsg1= frmsD[jFr]
           fsg1['alfS']=frmsD[jFr-1]['alfE']
           print(f'{jFr:3d} {jFr+1:3d}  {jFr+2:3d} x-x   alfS {frmsD[jFr]["alfS"]:5.1f}')
           # sTyp=fxx means that the center point is
           # prescribed and has not to be calculated
           if ('fc'==fsg1['sTyp']):
             fsg2= frmsD[jFr+1]
             if 'f'==fsg2['sTyp'][0]:
                print('straight lines not implemented')
             else:
               fsg3=frmsD[jFr+2]  
               if ('tc'==fsg2['sTyp']):           
                 alfRbd=float(0.0)
                        
                 fsg1,fsg2,fsg3 = self.tcMake(fsg1,fsg2,fsg3,alfRbd)       
                        
           jFr+=2

        
       # if the last character in the section sequence is a z the value of alfE
       # is interpreted as the z coordinate of the gunwale. Note that alfE 
       # starts at the z axis, therefore sin and cos are swapped in the array
       
       # fg, ax = plt.subplots(1, 1)
       fg = self.acg.getFg()
       ax = self.acg.getAx()

       sCfX= 1.0; sCfY = 1.0;
       
       sX = fName[-6:-4]
       if ('13'==sX) or ('14'==sX):
          kX = 1
       else:
          kX = -1
          
       scG = 1.0
       
       kX=self.acg.getJc()
       
       if kX==1:
         print('using large canvas')  
         yzAdd = 3000; 
           
         # dimensions of drawing box    
         xL = -0.2*yzAdd; xR = self.hb['b'] + 0.3*yzAdd
         hU = self.hb['h'] - self.yz['z'] + yzAdd
         hL = 0.25*(hU - self.hb['h']) - 0.3*yzAdd

       if kX==2:
         print('using canvas 2')  
         yzAdd = 2000; 
           
         # dimensions of drawing box    
         xL = -700; xR = self.hb['b'] + 0.1*yzAdd
         hU = self.hb['h'] - self.yz['z'] + 0.35*yzAdd
         hL = 0.25*(hU - self.hb['h']) - 0.5*yzAdd
         
         
       if kX==3:
         yzAdd  = 20    # acTest2
           
         # dimensions of drawing box    
         xR = 1.7*self.hb['b']; xL = -yzAdd 
         hU = self.hb['h'] - self.yz['z'] + yzAdd
         hL = 0.3*(hU - self.hb['h']) - 3.55*yzAdd
         xR = scG*xR; xL=scG*xL; hU = scG*hU; hL=scG*hL;

       if kX==4:
         print('using canvas 4')  
         yzAdd  = 30    # acTest2
           
         # dimensions of drawing box    
         xR = 0.80*self.hb['b']; xL = -2*yzAdd 
         hU = self.hb['h'] - self.yz['z'] + yzAdd
         hL = -0.4*(hU - self.hb['h'])
         xR = scG*xR; xL=scG*xL; hU = scG*hU; hL=scG*hL;

       if kX > 0:   
         ax.axis([sCfX*xL, sCfX*xR, sCfY*hL, sCfY*hU])
         ax.set_aspect("equal")

       colPlt=['None','Green','Blue','Red']
       
       jF = 0;
       for frmD in frmsD_:
         vF = self.vF_[jF]    
         plt.plot(vF[0],vF[1], marker='x', color='Red')          
         jF+=1
           
         m = 1; mC = 1
         nFr = len(frmD)
         print('   seq     fhi      d        R        y        z       t1       bta2       alfS       alfE')       
         while m < nFr:
             fsgX = frmD[m]
             seq2='---'
             if 0==(m % 2):
               seq2 = fsgX['seq']
             tht1 = fsgX['alft1']; tht2 = fsgX['bta2']

             # tht1,tht2= self.circ36(fsg2, seq2, jF)
             # mpc.Arc takes diameter as input
             scR = 2.0     # matplotlib arc function requires diameter of ellipse/circle
             R = scG*scR*fsgX['r'];  vC_=scG*fsgX['vC']
             
             if 'c'==fsgX['sTyp'][1]:
                vC__= vC_ + vF 
                pac = mpc.Arc(vC__, R, R, angle= tht1, theta1= 0, theta2= tht2, color= colPlt[mC])
             
             print('%d  %s %7.2f  %7.2f  %7.2f  %7.2f  %7.2f  %7.2f  %7.2f  S %7.2f  E %7.2f %s' 
                  %(m, seq2,fsgX['fhi'],fsgX['d'],fsgX['r'],fsgX['y'],fsgX['z'],tht1,tht2,fsgX['alfS'],fsgX['alfE'],colPlt[mC]))
             ax.add_patch(pac)
             if kX < 0:
                hU = 1000
                xL = -3; hL = -3
             
             if False: # fsgX['r'] < 2*hU:
               plt.plot(vC_[0],vC_[1], marker='x', color='Black')
               sX = "%3d" % m
               plt.text(vC_[0],vC_[1], s=sX)
               plt.text(xL + 2, hL+5, s=fName[-14:-4] + '   ' + seq2)
               
             fg.canvas.draw()
             mC+=1
             if mC > 3: mC = 1
             m+=1
             

       # save frmsD in module AcGlobal
       self.acg.setFrm(frmsD)

       # fg.savefig(
       fPlotName = fName[0:-4] + '_plot.png'
       fg.savefig(fPlotName) 
       print('plot to ' + fPlotName)
       
       
       datName = fName[0:-4] + '.dat'
       datFl = open(datName,'wb')
       pickle.dump(frmsD, datFl)
       print('data to ' + datName)
       


