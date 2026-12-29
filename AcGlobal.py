#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed May 20 12:19:25 2026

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

 Copyright 2026 Juergen Humt
"""

from abc import ABC, abstractmethod


class AcGlobal(ABC):
    frmsD = None
    

    sCG   = 1.0
    sCx   = 1.0
    sCy   = 1.0
    sCz   = 1.0

    
    jCnvs = -1
    
    fg    = None # common graphic
    ax    = None
    acc   = None # instance of AcCntr


    @classmethod
    def getJc(cls):
        return cls.jCnvs
  
    @classmethod
    def setJc(cls,jCnvs):
        cls.jCnvs = jCnvs     

    @classmethod
    def getAcc(cls):
        return cls.acc
  
    @classmethod
    def setAcc(cls,acc):
        cls.acc = acc     

    @classmethod
    def getFg(cls):
        return cls.fg
  
    @classmethod
    def setFg(cls,fg):
        cls.fg = fg     
        
    @classmethod
    def getAx(cls):
        return cls.ax
  
    @classmethod
    def setAx(cls,ax):
        cls.ax = ax        
        
    @classmethod
    def getFrm(cls):
        return cls.frmsD

    @classmethod
    def getSc(cls,cX=None):
      if None==cX:  
        return cls.sCG
      elif 'x'==cX:
        return cls.sCx  
      elif 'y'==cX:
        return cls.sCy      
      elif 'z'==cX:
        return cls.sCz

    @classmethod
    def setSc(cls,sC, cX=None):
      if None==cX:  
        cls.sCG= sC
      elif 'x'==cX:
        cls.sCx= sC
      elif 'y'==cX:
        cls.sCy=sC
      elif 'z'==cX:
        cls.sCz=sC
        
        
    @classmethod
    def setFrm(cls, frmsD):
        cls.frmsD = frmsD

def __init__(self):
  self.setSc(1.0)
  self.setSc(1.0,'x')
  self.setSc(1.0,'y')
  self.setSc(1.0,'z')
  
  
  print('AcGlobal init')
