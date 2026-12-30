#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sat May  9 23:05:28 2026

@author: jhumt

conda install -c defaults spyder=6.1.3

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

 Copyright 2026 Juergen Humt
"""

import os
import matplotlib.pyplot as plt
import matplotlib.patches as mpc
import matplotlib.image as mpimg


import numpy as np
from abc import ABC, abstractmethod
from math import sin, cos, tan, atan, atan2, sqrt, pi
from utilPY import vRot, chk36, mkCrc
import scipy.interpolate as sInt

import AcGlobal


class AcCntr(ABC):
    """Base class for all geometric objects."""
    
# This is a class-level variable (shared across subclasses)
    cntData = {"y":[], "zu":[], "zl":[], "ny":0, "nzu":0, "nzl":0}
    cntInt = {"y":[], "zu":[], "zl":[]}
    
    cDirStr='x'
    acg = None  # this variable stores an instance of AcGlobal
    bgImg = 'Corben_Super_Ace.jpg'  # background image next to the input file, set it before the first AcCntr(...)
    
    
    shared_config = "Global Default Value"

    _dCol = '#808000' 
    @classmethod
    def get_cDir(cls):
        return cls.cDirStr


    @classmethod
    def set_cDir(cls, cDir, cDirAr=None):
        if cDir not in cls.cntData.keys():
           print(f'set_cDir: invalid coordinate direction {cDir}')
           return None
        if None==cDirAr:
          cls.cDirStr = cDir
        else:
          for k in range(4):
            cD = cDirAr[k]
            if cD in cls.cntData.keys():
              if not '-'==cD[0]:
                 cls.cntInt[k]=cD 
            else:
              print(f'set_cDir: invalid coordinate direction for interpolation {cDir}')
              return None

    @classmethod
    def get_cntr(cls,cX=None):
       if None==cX:
         return cls.cntData[cls.cDirStr]
       else:
         return cls.cntData[cX]  

    @classmethod
    def get_n(cls,cX=None):           
       if None==cX:
         nStr = 'n'+cls.cDirStr   
       else:
         nStr = 'n'+cX
         
       return cls.cntData[nStr]  
   
      
    @classmethod
    def set_val(cls, data, cX=None): 
      if None==cX:
        cls.cntData[cls.cDirStr].append(data)
        n = len(cls.cntData[cls.cDirStr])
        nStr= 'n'+cls.cDirStr
      else:
        cls.cntData[cX].append(data)
        n = len(cls.cntData[cX])
        nStr= 'n'+cX
      
      cls.cntData[nStr]=n         


    @abstractmethod
    def set_data(self, outDt):
        """Abstract method that subclasses must implement."""
        pass
    
    @abstractmethod
    def plot(self, ax):
        """Each subclass must implement its own plotting logic."""
        pass

    @abstractmethod
    def getYZ(self, x, jSg):
        """Each subclass must implement its own YZ-value return logic."""
        pass
    
    def getL(self):
      cDir = list(self.cntInt.keys())
      cVal = []      
      sC = self.acg.getSc()
     
      for cD in cDir:
       self.set_cDir(cD)
       sgE = self.getDat('a')
       sgS = self.getDat('a',nC=1) 
       l= sC*(sgE['vEv'][0] - sgS['vSv'][0])
       cVal.append(l) 
    
      return cVal[0],cVal[1],cVal[2]
  
    
    def get3(self, x):
       cDir = self.cntInt.keys()
       cVal = []
       for cD in cDir:
         if not 'n'==cD[0]:  
           yz=self.get1C(x,cD)
           cVal.append(yz)
       
       return cVal

    
    def get1C(self,x,cD=None):
       if None==cD:
          cD = self.get_cDir()
          
       cSeg = self.getSeg(x,cD)
       if not None==cSeg:
         yz = cSeg['obj'].getYZ(x,cSeg)
         if 'y'==cD[0]:
           # the half-breadth is measured from the centre line yc of the top
           # view (one straight line), without it from the start point of y
           if 'yc' in self.cntData.keys():
             sN = self.cntData['yc'][1]
             yz = yz - sN['obj'].getYZ(x, sN)
           else:
             yzC = self.get_cntr()  
             sN = yzC[0]
             yz = yz- sN['vEv'][1]
       else:
           yz=-1e10
           
       return yz 
         
        
    def getDat(self, cX, nC=None, yzC=None):
    # return a curve segment of the current
    # globally set direction
      print('x---------------x')
      if None==yzC:
        yzC = self.get_cntr()      
      if None==nC:
        if not 'n'==cX:
          # return last segment  
          n= self.get_n()
          return yzC[n-1]
        elif 'n'==cX:
          return self.get_n()
        else:
          return None
      else:
        return yzC[nC]          


    def getSeg(self,x,cX):
    # find the segment that contains x
      if cX not in ['y','zu','zl']:
         print(f'no values for direction {cX}')
         return None
     
      self.set_cDir(cX)
      yzC = self.get_cntr()
        
      jSg = 1
      while jSg < len(yzC):
        xMn = yzC[jSg]['vSv'][0]
        if x > xMn:
          xMx = yzC[jSg]['vEv'][0]
          if x < xMx:
            return yzC[jSg]
        jSg+=1
        
      print(f"no segment found for x= {x}")
      return None
  

    def __init__(self, fName, acData):
      print('AcCntr init')
      
      self.acg = AcGlobal.AcGlobal()      
      
      fName = os.path.join(os.path.dirname(os.path.abspath(fName)), self.bgImg)
      if os.path.exists(fName):
        img=mpimg.imread(fName)
      else:
        # the drawings are not part of this repository, see README.md
        print(f'no background image {self.bgImg}')
        img=np.ones((912, 1445, 3))
      
      fg, ax = plt.subplots(1, 1)
      self.acg.setFg(fg)
      self.acg.setAx(ax)
      
      fg.set_size_inches(12.5, 7.0)
      # fig.savefig('test2png.png', dpi=100)
      
      sCf=3.80
      ax.axis([-6*sCf,380*sCf, -5*sCf, 240*sCf])  # z and y contour 
      ax.set_aspect("equal")

      # the line below turns the picture upside down, since even a
      # png that had been rotated in the file showed up the wrong way round
      imgRot = img[::-1, :, :]
      imgplot=ax.imshow(imgRot)

      ax.grid()
      for acDat in acData:
        prvObj=None
        cStr = acDat[0]
        
        if not cStr in self.cntData.keys():
           self.cntData.update({cStr : []})
           self.cntData.update({'n'+cStr : 0})
           try:
             xM=float(acDat[1][0][0])
           except ValueError:
             # if the first item is not a number it is the
             # designation of the contour line from which 
             # the new one starts and the next item is the
             # segement whose end coordinates are the 
             # starting point for the new contour
             cDir= acDat[1][0][0]; nSeg=int(acDat[1][0][1])
             self.set_cDir(cDir)
             cSeg = self.getDat(cDir,nC=nSeg)
             acDat[1][0][0] = cSeg['vEv'][0];
             acDat[1][0][1] = cSeg['vEv'][1];
             
             plt.plot(cSeg['vEv'][0],cSeg['vEv'][1], marker='X', color='Green')             
             print(cSeg['vEv'])
             pass
              
        self.set_cDir(cStr)
        print(f'cDir {self.get_cDir()}')
        
        for cF in acDat[1:len(acDat)]:
          if 'dmy'==cF[1][1]:   
            obj = DmyInit(cF[0][0], cF[0][1], cF[0][2])          
          else:
            # contour Segment previous is needed to make the sequence consecutive  
            cSp = prvObj.getDat(cStr)        
            if 'ln'==cF[1][1]:
               if "d"==cF[1][0]:
                 cFx1=cF[0][2]; cFx2=cF[0][3]; cF[1][0]="False"
               else:
                 cFx1= 0.0; cFx2=None                 
               obj= Line(cF[0][0],cF[0][1],cF[0][2],cF[0][3],cSp,d=cFx1, alfS=cFx2, asm=cF[1][0])
            elif 'cr'==cF[1][1]:
              obj= Circle(cF[0][0],cF[0][1],cF[0][2],cF[0][3],cF[0][4],cSp,dStr=cF[1][0])           
            elif 'sp'==cF[1][1]:
              obj= Circle(cF[0][0],cF[0][1],cF[0][2],cF[0][3],cF[0][4],cSp,dStr=cF[1][1])

            obj.plot(ax)
  
          prvObj = obj   
   

      fPlotName = fName[0:-4] + '_plot.png'
      fg.savefig(fPlotName) 
      print('plot to ' + fPlotName)

    def set_data(self, outDt):
        pass
        
    def plot(self, ax):        
        pass
          
    def getYZ(self, x, cS=None):
        pass          
        
     
     
class Line(AcCntr):
    def __init__(self, x1, yz1, x2, yz2, cSp, d=0.0, alfS=None, asm="True", col=None):
      # asm (alfa start modify) = True means that the slope of the line
      # at the start point ist modified to match the slope at the end
      # of the previous segment
      # x1,yz1,x2,yz1    start and end point of line
      # d, alfS          distanz and angle from start point x2, yz2 are calculated 
      # 
      if None==col:
          col='#276800'
                
      # get the previous segment     
      vEp_  = cSp["vEv"]
      vSv = np.array([x1,yz1])

      if not None==alfS:
        alfSr = np.deg2rad(alfS)  
        x2  =  x1 + d*cos(alfSr)
        yz2 = yz1 + d*sin(alfSr)
      else:
        dX = (x2-x1) 
        dYZ = yz2-yz1
        if abs(dX) < 1.0e-10:
          if dYZ < 0:
            alfS = 270
          else:
            alfS = 90
        else:    
          alfS = np.rad2deg(atan2((dYZ),dX))
      
      # if slope is modified the end point 
      # of the line is rotated
      if "True"==asm:
        alfEp= cSp["alfE"]
        dAlf = alfS - alfEp
        v_ = np.array([x2-x1, yz2-yz1])
        vr_ = vRot(v_[0],v_[1],dAlf)
        v2_ = vSv + vr_
        alfS = alfEp
      else:
        v2_ = np.array([x2, yz2])
            

      x2 = v2_[0]; yz2 = v2_[1]

      dV_ = vEp_ - vSv 
      vSv = vEp_
      vEv = v2_ + dV_

      cS_ ={"alfS": alfS, "alfE": alfS, "vSv": vSv, "vEv": vEv, "obj":self, "col": col, "sTyp":"ln"}
      self.set_data(cS_)   


    def set_data(self, outDt):
        self.set_val(outDt)

    def plot(self, ax):
        # get segment of current global direction
        cS_= self.getDat('q')
        vSv = cS_['vSv']; vEv = cS_['vEv']
        ax.plot([vSv[0], vEv[0]], [vSv[1], vEv[1]],color=cS_["col"])
        
    def getYZ(self, x, cS=None):
        """YZ-value return logic."""
        if None==cS:
          cS = self.getSeg(x)
        if 'ln'==cS["sTyp"]:        
          yz = tan(np.deg2rad(cS["alfS"]))*(x - cS["vSv"][0]) + cS["vSv"][1]
          return yz
        else:
          print(f"wrong segment type {cS['sTyp']} x= {x}")


    
class Circle(AcCntr):
    
    def __init__(self, x, yz, r, tht1, fhi, cSp, dStr='l', asm=True, col=None):
        # x, y arc center
        # r    radius
        # tht1 and fhi are for plotting only
        # tht1 starting angle of arc
        # fhi  arc length
        # 
        # dStr direction of curvature
        # asm  make start angel same as end
        #      angle of previsous segement
        #
        if None == col:
          col= '#6768F7'

        if 'l'==dStr:
          cF = 1.0
        else:
          cF = -1.0
          
        vEp_  = cSp["vEv"]

        if asm:
          alfEp= cSp["alfE"]
          alfS = alfEp
          if 'l'== dStr:
            tht1 = alfEp - 90
            alfE = alfEp + fhi
            tht1_ = tht1  # tht1_ is the angle needed for plotting 
            alfR = alfEp - 90
          else:
            tht1 = alfEp + 90  
            alfE = alfEp - fhi
            tht1_ = tht1 - fhi
            alfR = alfEp + 90
        else:
          if 'l'== dStr:
            alfS = 360 - tht1
          else:
            alfS = tht1
        
        
        alfS = chk36(alfS)
        alfE = chk36(alfE)           
        tht1_ = chk36(tht1_)
        alfR = chk36(alfR)
        
       
        vR = np.array([cos(np.deg2rad(alfR)), sin(np.deg2rad(alfR))])
        vC = vEp_ - r*vR
        vS = vEp_
        vE = vC + r*np.array([cos(np.deg2rad(alfR+cF*fhi)), sin(np.deg2rad(alfR+cF*fhi))])
      
        
        x  = vC[0]
        yz = vC[1]
        #        frSegD={"r": acData[4+jK][0], "alfS":acData[4+jK][1], "alfE":float(acData[4+jK][1]), "y":float(acData[4+jK+1][0] - self.yz['y']), "z":float(acData[4+jK+1][1]-self.yz['z']), "fStn":fStn, "sTyp":acData[4+jK+1][2], "vC": np.array([0, 0]), "vR": np.array([0, 0]), "vS": np.array([0, 0]), "vE": np.array([0, 0]), "alft1": 0.0, "bta2": float(0.0), "fhi": float(0.0),  "fhi18": float(0.0), "dIr": 0, "d":0}; 
        cS = {"r":r, "cX":x, "cYZ":yz, "tht1": tht1_, "fhi": fhi,"alfS": alfS, "alfE": alfE, "vSv": vS, "vEv": vE, "alfR": alfR, "vSv": vS, "vEv": vE, "vC":vC, "dStr":dStr, "obj":self, "col":col, "sTyp":"cr"}
        self.set_data(cS)                


    def set_data(self, outDt):
        self.set_val(outDt)        
        
        
    def plot(self, ax):
        # get segment of current global direction
        cS_ = self.getDat('q')       
        # mpc.Arc uses diameter instead of radius
        r = 2*cS_['r']
        pac = mpc.Arc( cS_['vC'], r, r, angle= cS_["tht1"], theta1= 0, theta2= cS_["fhi"], color= cS_["col"])
        ax.add_patch(pac)

                
    def getYZ(self, x, cS=None):
        eps = 1.0e-10
        """YZ-value return logic."""
        if None==cS:
          cS = self.getSeg(x)
          
        if 'cr'==cS['sTyp']:
          vC= cS['vC']
          r = cS['r']
          vS = cS['vSv']
          vE = cS['vEv']
          ta1 = sqrt((r/(x-vC[0]))**2 -1.0)
          fhi1 = atan(ta1); fhi1d = np.rad2deg(fhi1)
          fhi2 = 2*pi + atan(-ta1); fhi2d = np.rad2deg(fhi2)
          y1 = vC[1] + r*sin(fhi1)
          y2 = vC[1] + r*sin(fhi2)
          b1 = (y1 > vS[1]) and (y1 < vE[1])
          b2 = (y2 > vS[1]) and (y2 < vE[1])
          if b1 and b2:
            if (abs(y2)-abs(y1)) < 1.0e-10:
                return y1
            else:
                print('unknown error in circel')
          else:
             if b1:
                return y1
             if b2:
                return y2
              
             if y1 > y2:
               yMax, yMin = y1, y2
             else:
               yMax, yMin = y2, y1
             dStr = cS['dStr']   
             if ('l'== dStr) and (yMin >= vC[1] - r - eps):
                return yMin
             elif  (yMax <= vC[1] + r + eps):
                return yMax
             else:
                print("ambigious solution for circle")  
                return None

          print("no y solution in circle ")
          return None
        else:
          print(f"wrong segment type {cS['sTyp']} x= {x}")            


class Ellipse(AcCntr):
    fsg1=None
    fsg2=None
    fsg3=None
    
    def __init__(self, a, b, cX=1.0, outFl=None):
      sq2= sqrt(2)
      L = sq2*(a-b)
      R1 = a - L
      alf1d = 45
      R4 = R1 + L/sq2
      R3 = 2*L + b
      tAlf3 = (L/2)/(R3 - R4)
      alf3 = atan(tAlf3)
      alf3d= np.rad2deg(alf3)
      alf4d = 90 - alf3d - alf1d
    
    
    
      fsg1={"r": R1, "alfS": 45, "alfE":90, "y":0.0, "z":cX*L, "sTyp": 'fc', "vC": np.array([0, 0]),  "vSv": np.array([0, 0]), "vEv": np.array([0, 0]), "alft1": float(45.0), "bta2": float(45), "fhi": float(0.0),  "dIr": 0, "d":0}; 
      fsg1["vC"]=np.array([fsg1["y"],fsg1["z"]])
    
      fsg2={"r": R4, "alfS": (45-alf4d), "alfE":45, "y":-L/2, "z":cX*L/2, "sTyp": 'tc', "vC": np.array([0, 0]),  "vSv": np.array([0, 0]), "vEv": np.array([0, 0]), "alft1": float(45 - alf4d), "bta2": float(alf4d), "fhi": float(0.0),  "dIr": 0, "d":0}; 
      fsg2["vC"]=np.array([fsg2["y"],fsg2["z"]])
      
      fsg3={"r": R3, "alfS":  0, "alfE": alf3d, "y":-2*L, "z":0, "sTyp": 'tc', "vC": np.array([0, 0]),  "vSv": np.array([0, 0]), "vEv": np.array([0, 0]), "alft1": float(alf3d), "bta2": float(alf3d), "fhi": float(0.0),  "dIr": 0, "d":0};
      fsg3["vC"]=np.array([fsg3["y"],fsg3["z"]])
    
      if cX < 0:
        fTmp=fsg1['alfS']; fsg1['alfS']= 360 - fsg1['alfE']; fsg1['alfE']=fTmp  
        fTmp=fsg2['alfS']; fsg2['alfS']= 360 - fsg2['alfE']; fsg2['alfE']=fTmp  
        fTmp=fsg3['alfS']; fsg3['alfS']= 360 - fsg3['alfE']; fsg3['alfE']=fTmp          

      self.fsg1 = fsg1; self.fsg2 = fsg2; self.fsg3 = fsg3; 


    def set_data(self):
        print(f"DatabaseWorker using config: {self.get_config()}")

        
    def plot(self, ax):
      fsg1=self.fsg1; fsg2=self.fsg2;  fsg3=self.fsg3
      colPlt=['None','Green','Blue','Red']
    
      scR = 2.0     # matplotlib arc function requires diameter of ellipse/circle
      R = scR*fsg1['r'];  vC_=fsg1['vC']; tht1 = fsg1['alfS']; tht2=fsg1['bta2']
      pac = mpc.Arc(vC_, R, R, angle= tht1, theta1= 0, theta2= tht2, color= colPlt[1])
      ax.add_patch(pac)
      
      R = scR*fsg2['r'];  vC_=fsg2['vC']; tht1 = fsg2['alfS']; tht2= fsg2['bta2']
      pac = mpc.Arc(vC_, R, R, angle= tht1, theta1= 0, theta2= tht2, color= colPlt[2])
      ax.add_patch(pac)
      
      R = scR*fsg3['r'];  vC_=fsg3['vC']; tht1 = fsg3['alfS']; tht2=1.025*fsg3['bta2']
      pac = mpc.Arc(vC_, R, R, angle= tht1, theta1= 0, theta2= tht2, color= colPlt[3])
      ax.add_patch(pac)
      print('  S        E       bta2       vCy       vCz')
      print('%6.3f   %6.3f    %6.3f   %6.2f    %6.2f'   % (fsg1['alfS'], fsg1['alfE'], fsg1['bta2'], fsg1['vC'][0], fsg1['vC'][1]))
      print('%6.3f   %6.3f    %6.3f   %6.2f    %6.2f'   % (fsg2['alfS'], fsg2['alfE'], fsg2['bta2'], fsg2['vC'][0], fsg2['vC'][1]))
      print('%6.3f   %6.3f    %6.3f   %6.2f    %6.2f'   % (fsg3['alfS'], fsg3['alfE'], fsg3['bta2'], fsg3['vC'][0], fsg3['vC'][1]))        

      plt.title(f"Ellipse at ({vC_[0]:6.2f}, {vC_[1]:6.2f})")
      plt.grid(True)
      plt.show()

    def getYZ(self, x):
        """YZ-value return logic."""
        cS = self.getYZ(x)
        pass


class Spline(AcCntr):
    def __init__(self, xAr, yAr, cSp, ax, col=None): # line_width, marker_size, alpha):
        if None==col:
            col='#3708F0'
    
        vEp  = cSp["vEv"]    
        alfEp= cSp["alfE"]
        
        csU = sInt.InterpolatedUnivariateSpline(xAr,yAr)   
        csU.set_smoothing_factor(0.5)
        y_ = csU(xAr)
    
        csD = csU.derivative()
        print('csD  %7.4f  %7.4f' %(np.rad2deg(csD(xAr[0])),np.rad2deg(csD(xAr[-1]))))
        
        dfhi =  csD(xAr[0])- np.deg2rad(alfEp)

        fhiR = np.rad2deg(dfhi)
        xd, yd = vRot(xAr, y_, fhiR)

        dX = vEp[0]-xd[0]; dY=vEp[1]-yd[0]
        dVx = xd + dX; dVy = yd + dY
        
        csUe = sInt.InterpolatedUnivariateSpline(dVx,dVy)   
        csUe.set_smoothing_factor(0.5)
        csDe = csUe.derivative(1)
        
        fhi2 = np.rad2deg(atan2((dVy[-1]-dVy[-2]),(dVx[-1]- dVx[-2])))
        print(f"fhi2 {fhi2:6.2f}")

        alfS = alfEp; alfE= np.rad2deg(atan(csDe(dVx[-1])));
              
        vS = np.array([dVx[0],dVy[0]]);  vE = np.array([dVx[-1],dVy[-1]]); 
        obj = self
        cS = {"xDt": dVx, "yDt":dVy, "alfS": alfS, "alfE": alfE, "vSv": vS, "vEv": vE, "obj":obj, "csUe": csUe, "col":col, "sTyp":"sp"}
        self.set_data(cS)
        

    def set_data(self,cS):
        self.set_val(cS)
        print("spline saved}")        


    def plot(self,ax):
        cS= self.getDat('y')
        dcol = cS["col"]        
        xD = cS['xDt']; yD = cS['yDt']
        ax.plot(xD, yD, color=dcol)
             

    def getYZ(self, x, cX):
        """YZ-value return logic."""
        cS = self.getSeg(cX,x)
        if 'sp'==cS['sTyp']:
           return cS['csUe'](x) 
        else:
          print(f'not a spline {cS["sTyp"]}')  
          return None

        
class DmyInit(AcCntr):
    
    def __init__(self, x, yz, alfE):
        # init dummy segment zero. Here the start position
        # and start Angle is set
        # 
        # x, yz start coordinates
        # alfE : end angle of element zero  
        # 
        cS_= {"alfS": 0.0, "alfE": alfE, "vSv": np.array([0.0, 0.0]), "vEv": np.array([x, yz]),  "dStr": "x", "sTyp":"dmy"}
        self.set_data(cS_)        
        print('init element zero')

    def set_data(self, outDt):
        self.set_val(outDt)


    def plot():
        print("segment zero not plotted")
        pass        

    def getYZ(self, x, jSg):
        """YZ-value return logic."""
        pass
    
    
    def sFnc(self, sc, xMn=0, xMx= 0.75, num=100):
        # generates a test spline
        x = np.linspace(xMn, xMx*pi, num)
        y = 0.2*np.sin(x) + 0.05*x
        yR = np.random.uniform(low=0.01, high=0.1, size=(len(y),))
        y=y + yR
        x = sc*x
        return np.array(x), np.array(y)


        
def main(arg1, arg2):
    cZ = DmyInit(0.0, 0.0, 20.0)    
    
    
if "__name__"=="__main___":    
    fg, ax = plt.subplots(1, 1)
    sCf=1.0
    ax.axis([-1*sCf,80*sCf, -5*sCf, 60*sCf])
    # ax.axis([36,48, 0, 5])    
    ax.set_aspect("equal")
    plt.grid()
    
    # 0. DmyInit, set start values
    cZ = DmyInit(0.0, 0.0, 20.0)
    # store graphic variables for other plots
    # cZ.set_data(datFl)

    x, yzSp = cZ.sFnc(4.0)
    
    prvObj=cZ
    datAr = []
    datAr.append([0.5,1.0, 5, 2, True])
    datAr.append([1.5,1.0, 15.0, 1.0, True])    
    datAr.append([0.0, 0.0, 5.0, 20, 30, 'r'])
    datAr.append([0.0, 0.0, 8.0, 20, 70, 'l'])
    datAr.append([0.0, 0.0, 5.0, 20, 25, 'r'])
    datAr.append([1.5,1.0, 15.0, 1.0, True])    
    
    datAr.append([0.0, 0.0, 35.0, 20, 10, 'r'])
    
    p1=[1.0,1.0]; p2=[2.0,0.5]; p3 = [4.0,2.0]; p4=[5.0,4.5]; p5=[6.0,0.5]
    
    r1,c1 = mkCrc(p1, p2, p3,jOut=2)
    r2,c2 = mkCrc(p2, p3, p4,jOut=2)
    r3,c3 = mkCrc(p2, p3, p5,jOut=2)

    datAr.append([0.0, 0.0, 35.0, 20, 10, 'r'])    

    #              x,  yz, r, tht1, fhi, cSp, dStr=
    datAr.append([0.0, 0.0, r1, 20, 30, 'l'])
    datAr.append([0.0, 0.0, r2, 20, 30, 'l'])
    datAr.append([0.0, 0.0, r3, 20, 30, 'r'])
    


    kTest= -1
    if kTest > 0:    
      for cF in datAr:
        cSp = prvObj.getDat('y')        
        if len(cF) < 6:
          obj= Line(cF[0],cF[1],cF[2],cF[3],cSp,asm=bool(cF[4]))
        else:
          obj= Circle(cF[0],cF[1],cF[2],cF[3],cF[4],cSp,dStr=cF[5])           

        obj.plot(ax)
        prvObj = obj   
         
         
    else:
        cSp = cZ.getDat('y')
        print("Generating line plot...")
        line1 = Line(0.5,1.0, 5, 9, cSp)
        line1.plot(ax)
        # line1.set_data(datFl)
        cSp = line1.getDat('y')
        line2 = Line(1.5,1.0, 15.0, 1.0, cSp, d=20, alfS=5, asm=True)
        # line2 = Line(1.5,1.0, 15.0, 1.0, cSp, asm=False)        
        line2.plot(ax)
        yz2 = line2.getYZ(15.0)

        
        # 1. Test the Circle
        # Inputs: x=0, y=0, radius=5, R=0.2, G=0.6, B=0.1
        print("Generating Circle plot...")
        cSp = line2.getDat('y')    
        c1 = Circle(0.0, 0.0, 5.0, 20, 30, cSp, dStr='r')
        c1.plot(ax)
        
        
        cSp = c1.getDat('y')
        c2 = Circle(0.0, 0.0, 8.0, 20, 70, cSp, dStr='l')
        c2.plot(ax)
    
        cSp = c2.getDat('y')
        sp1 = Spline( x, yzSp, cSp, ax)
        sp1.plot(ax)
        
        cSp = sp1.getDat('y')
        # cSp = c2.getDat('y')
        c3 = Circle(0.0, 0.0, 5.0, 20, 25, cSp, dStr='r')
        c3.plot(ax)
        
        ySp=sp1.getYZ(33.0, 'y')
        cSp = c3.getDat('y')  
        line4 = Line(1.5,1.0, 5.0, 1.0, cSp)
        line4.plot(ax)
        
        cSp = line4.getDat('y')    
        c4 = Circle(0.0, 0.0, 35.0, 20, 40, cSp, dStr='r')
        c4.plot(ax)
        y4 = c4.getYZ(35.0, 'y')

    
        print("Generating Ellipse plot...")    
        elps = Ellipse(8,5.5)
        elps.plot(ax)
        
        fg.savefig("AcCntr.png") 
       
if __name__ == "__main__":
    main()        
