#! /usr/bin/env python3
# Licensed under a GPLv3 style license - see LICENSE

import numpy as np
import os.path
import sys
import os
from datetime import datetime
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation
import astropy.units as u
from astropy.constants import c

from .template import read_tpl
from .readmultispec import readmultispec
from .airtovac import airtovac

from .FTS_resample import resample, FTSfits

"""
Instrument file for all data with ESO Phase 3 format from
https://archive.eso.org/scienceportal/home

Currently tested for the following instruments:
- CRIRES+
- ESPRESSO
- HARPS
- NIRPS
- UVES
- XSHOOTER

Open tasks/problems:
- best/right pixel range for separation in viper (user input?)
	- making sure not to cut through H-Alpha line in XSHOOTER
- ip_guess for different instrument resolutions ?
- different telescope parameters for ESPRESSO
- adding other instruments (CES) ?
"""

# see https://github.com/mzechmeister/serval/blob/master/src/inst_FIES.py

oset = '1:12'

ip_guess = {'s': 300_000/100_000/ (2*np.sqrt(2*np.log(2))) } 

class observation:

    def __init__(self, filename, targ, *args):

        self.filename = filename

        self.hdu = hdu = fits.open(filename, ignore_blank=True)
        self.hdr = hdr = hdu[0].header
        self.instr = instr = hdr.get('INSTRUME', 'none')
        self.specsys = specsys = hdr.get('SPECSYS', 'none')
        
        ra = hdr.get('RA', np.nan)
        de = hdr.get('DEC', np.nan)

        try: 
            # use midtime of observation if available
            dateobs = Time(hdr["ESO DRS TMID"], format='mjd').isot
            exptime = 0
        except:
            dateobs = hdr['DATE-OBS']
            exptime = hdr.get('EXPTIME', 0) 

    #    if instr == 'HARPS': berv = hdr['ESO DRS BERV']
     #   if instr in ('ESPRESSO', 'NIRPS'): berv = hdr['ESO QC BERV']
      #  if instr == 'UVES': berv = hdr['ESO QC VRAD BARYCOR']
        
        # use berv if available in header
        # otherwise calculate in viper
        berv_keys = ['ESO DRS BERV', 'ESO QC BERV', 'ESO QC VRAD BARYCOR']
        berv = next((hdr[k] for k in berv_keys if k in hdr), None)       
       
        if berv == None:
            # telescope position from header
            try:
                # still to do for ESPRESSO, 4 telescopes available
                self.location = EarthLocation.from_geodetic(lat=hdr['ESO TEL GEOLAT'] * u.deg, lon=hdr['ESO TEL GEOLON'] * u.deg, height=hdr['ESO TEL GEOELEV'] * u.m)
            except:
                # if not available, set to zero
                print('Telescope position and BERV not found in HEADER. BERV is set to zero.')
                self.berv = berv = 0            
        else:
            self.berv = berv
        
        targdrs = SkyCoord(ra=ra*u.deg, dec=de*u.deg)        
        if not targ: targ = targdrs
         
        midtime = Time(dateobs, format='isot', scale='utc') + exptime/2. * u.s
        bjd = midtime.tdb
        
        self.bjd, self.targ = bjd, targ

    	# ESO Phase 3 format
	    # entire 1D spectra - separation into smaller chunks for viper        
        wave = hdu[1].data[0][0]   
        
        if instr == 'NIRPS':
            # use non-telluric corrected spectrum
            spec = hdu[1].data[0]['FLUX_EL'] 
        else:
            spec = hdu[1].data[0][1]
        
     #   print(hdu[1].columns)
        err = spec*0 #hdu[1].data[0][2]
           
        # remove barycentric correction
        # will be done in viper   
        if specsys == 'BARYCENT':  wave *= 1-berv/3e5
        
        self.wave_all, self.spec_all, self.err_all = wave, spec, err
        
    def Spectrum(self, order):    
    
        if 1:
            # seperate 1D spectrum into smaller chunks
            px = 2048	# pixel number of original data ?
            offset = 0
            # making it a user option in the future?
            # offset to not cut trough H-alpha line
            if self.instr in ('XSHOOTER'): offset = 500
            
            spec = self.spec_all[order*px+offset:(order+1)*px+offset]
            wave = self.wave_all[order*px+offset:(order+1)*px+offset]
            err = self.err_all[order*px+offset:(order+1)*px+offset]

        # convertion between nm and Angstroem
        if self.instr in ('CRIRES', 'XSHOOTER'): wave *= 10
        
        if self.instr not in ('ESPRESSO', 'NIRPS', 'CRIRES', 'CORALIE'): 
            wave = airtovac(wave)

        pixel = np.arange(spec.size)
        flag_pixel = 1 * np.isnan(spec)		# bad pixel map
        flag_pixel[spec==1] |= 1
        flag_pixel[spec<=0] |= 1

        return pixel, wave, spec, err, flag_pixel


def Tpl(tplname, order=None, targ=None):
    '''Tpl should return barycentric corrected wavelengths'''

    wave, spec = read_tpl(tplname, inst=os.path.basename(__file__), order=order, targ=targ)

    return wave, spec


def FTS(ftsname='None', dv=100):

    return resample(*FTSfits(ftsname), dv=dv)


def write_fits(wtpl_all, tpl_all, e_all, list_files, file_out):

    file_in = list_files[0]

    # copy header from first fits file
    hdu = fits.open(file_in, ignore_blank=True)
    hdr = hdu[0].header

    hdr = fits.Header()

    hdu0 = fits.PrimaryHDU()
    
    # write data to the file
    table_all = [hdu0]
    
    o_max = np.max(list(tpl_all.keys()))
    
    for order in np.arange(0, o_max+1):
 #   for order in tpl_all:
        if order in list(tpl_all.keys()):
            c1 = fits.Column(name='wave', array=wtpl_all[order], format='F')
            c2 = fits.Column(name='flux', array=tpl_all[order], format='F')
        else:
            c1 = fits.Column(name='wave', array=wtpl_all[o_max]*0, format='F')
            c2 = fits.Column(name='flux', array=tpl_all[o_max]*0, format='F')

        table_all.append(fits.BinTableHDU.from_columns([c1, c2]))

    hdul = fits.HDUList(table_all)
    
    hdul.writeto(file_out+'_tpl.fits', overwrite=True)
    hdul.close()
