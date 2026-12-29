#!python
#
# Atmospheric dispersion as function of elevation
# Mostly stuff extracted from area_refraction.py
# but about dispersion and not the spatial-differential aspect

import numpy as np
import matplotlib.pyplot as plt

from astropy.coordinates import (EarthLocation, SkyCoord, ICRS, FK5, AltAz,
                                 Angle, Longitude)
import astropy.units as u
from astropy.time import Time
from astropy.table import Table

# To suppress errors about out of date IERS file
from astropy.utils.iers import conf
conf.auto_max_age = None

from astroplan import FixedTarget, Observer
from pytz import timezone

degtorad = np.pi / 180.0

# Saemundsson formula for refrac as func of true altitude, returns in radians
# with a = atrue in deg: R in min = 1.02 * cot(a + 10.3/(a + 5.11))
def refrac_true(elev_rad):
    degtorad = np.pi / 180.0
    elev_deg = elev_rad / degtorad
    r_arcmin = 1.02 / np.tan( (elev_deg + 10.3 / (elev_deg + 5.11)) * degtorad)
    r_rad = r_arcmin / 60.0 * np.pi / 180.0
    return r_rad

# Default pressure = 101.0 kPa, temp = 10 deg C
# 1 atm = 101.3 kPa.  At 6500-8000 ft, expect ~80-75 kPa.
pressure = 101.0
# pressure = 101.0 * 1000. * u.Pa
temp = 10.0

# refrac as function of elevation

elevation = np.arange(1, 90, 0.2) 
elevrad = elevation * degtorad
refrac_rad = refrac_true(elevrad)

refrac = (pressure / 101.0) * 283.0 / (273.0 + temp) * refrac_rad
refrac_sec = refrac / degtorad  * 3600.0

# -----
# Set the location

hopkins = EarthLocation.of_site('mmt')
kittpeak = EarthLocation.of_site('kpno')

# KPNO is about 2096 m, MMTO 2606 m
# for example, https://www.mide.com/air-pressure-at-altitude-calculator
# 2096 m at 15 C -> 0.78 atm, 2606 m at 15 C -> 0.73 atm,
# it's weakly dependent on temp: at 0 C, it's 0.76 and 0.71 atm resp.

# astroplan. kpno is probably predefined but pressure may not be
# observer_kpno = Observer.(name='Kitt Peak', location=kittpeak, pressure=0.8 * u.bar, relative_humidity=0.25, temperature=10 * u.deg.C, timezone=timezone('US/Arizona'), description='Mayall? at Kitt Peak, AZ')
observer_kpno = Observer.at_site('kpno')
observer_kpno.pressure = 0.8 * u.bar
print(observer_kpno)

# Test fields and times. Use a field that is fairly low at transit
# Dec -25 transits at about airmass 1.85, altitude 32.9 deg
# If precession is a concern, maybe try two diff fields since the motion
# of the north pole is toward about RA ~ 3 ??

testra = "13:00:00"
testdec = "-25:00:00"
fieldcen_ra = Angle("13h00m00s")
fieldcen_dec = Angle("-25d00m00s")
fieldcen = SkyCoord(fieldcen_ra, fieldcen_dec, frame='icrs')
# fieldcen = SkyCoord(testra, testdec, frame='icrs', unit=(u.hourangle, u.deg))
# For this field and KPNO, I used skycalc to find when it transits
# on ~ 2000 Apr 2 and 2025 Apr 2, in UTC
time1str = "2000-04-02 07:43:00"
time2str = "2025-04-02 07:44:00"
time2000 = Time(time1str)
time2025 = Time(time2str)

time_obs = time2025

# Make a vector of ra and dec for getting dispersion at different
# elevations

array_dec = Angle(np.arange(-35,33), unit=u.deg)
npts = len(array_dec)
array_ra  = Angle(np.repeat(13.0, npts), unit=u.hour)
array_coord = SkyCoord(array_ra, array_dec, frame='icrs')

# Calculate hour angle, (apparent?) azimuth, elevation

# if you don't specify a pressure or set pressure = 0, you should get
# no refraction.  transform_to() was rather slow - maybe just the first time
# if it downloads an iers file.
# Strictly, sea level is 101325 Pa, so 80,000 Pa is 0.79 atm
# where 0.78 atm would be a little closer?
pressure_kpno = 80. * 1000. * u.Pa
pressure_mmt  = 73. * 1000. * u.Pa
wl4 = 0.4 * u.micron
wl5 = 0.5 * u.micron
wl7 = 0.7 * u.micron
wl10 = 1.0 * u.micron
# maxradius = 1.6

altaz_frame_p0 = AltAz(obstime = time_obs, location = kittpeak)
altaz_frame_pkpno = AltAz(obstime = time_obs, location = kittpeak, pressure = pressure_kpno, obswl = wl7)
altaz_frame_pkpno2000 = AltAz(obstime = time2000, location = kittpeak, pressure = pressure_kpno, obswl = wl7)
fieldcen_altaz_p0 = fieldcen.transform_to(altaz_frame_p0)
fieldcen_altaz_pkpno = fieldcen.transform_to(altaz_frame_pkpno)

altaz_frame_pmmt_wl4 = AltAz(obstime = time_obs, location = hopkins, pressure = pressure_mmt, obswl = wl4)
altaz_frame_pmmt_wl5 = AltAz(obstime = time_obs, location = hopkins, pressure = pressure_mmt, obswl = wl5)
altaz_frame_pmmt_wl7 = AltAz(obstime = time_obs, location = hopkins, pressure = pressure_mmt, obswl = wl7)
altaz_frame_pmmt_wl10 = AltAz(obstime = time_obs, location = hopkins, pressure = pressure_mmt, obswl = wl10)

fieldcen_altaz_pmmt_wl4 = fieldcen.transform_to(altaz_frame_pmmt_wl4)
fieldcen_altaz_pmmt_wl5 = fieldcen.transform_to(altaz_frame_pmmt_wl5)
fieldcen_altaz_pmmt_wl7 = fieldcen.transform_to(altaz_frame_pmmt_wl7)
fieldcen_altaz_pmmt_wl10 = fieldcen.transform_to(altaz_frame_pmmt_wl10)

array_altaz_pmmt_wl4 = array_coord.transform_to(altaz_frame_pmmt_wl4)
array_altaz_pmmt_wl5 = array_coord.transform_to(altaz_frame_pmmt_wl5)
array_altaz_pmmt_wl7 = array_coord.transform_to(altaz_frame_pmmt_wl7)
array_altaz_pmmt_wl10 = array_coord.transform_to(altaz_frame_pmmt_wl10)

# print(fieldcen_altaz_p0)
# print(fieldcen_altaz_pkpno)
# The important parts are: no refrac az, alt (179.96314566, 32.89824134)
# with refrac az, alt (179.96314566, 32.91837616), where it defaulted to 0.0 deg C and obswl=1 micron
# refrac makes a difference of 0.020135 deg = 72.5 arcsec, in Alt, no diff in Az
# with obswl = 0.7 micron: az, alt (179.96314566, 32.91849711), which is 0.44 arcsec
# different from 1 micron (as one might expect from the usual size of the atmospheric
# dispersion effect)
# with obswl = 0.4 micron: az, alt (179.96314566, 32.91900713)
# so the alt is 32.91900713, 32.91849711, 32.91837616 for 0.4, 0.7, 1.0 micron
# these are 0.00063097, 0.00012095, 0 deg offset in alt
# which is  2.271, 0.435, 0 arcsec offset in alt (at elev 32.9 deg = 1.84airmass)

alt_4min5 = array_altaz_pmmt_wl4.alt - array_altaz_pmmt_wl5.alt
alt_4min7 = array_altaz_pmmt_wl4.alt - array_altaz_pmmt_wl7.alt
alt_4min10 = array_altaz_pmmt_wl4.alt - array_altaz_pmmt_wl10.alt
alt_5min10 = array_altaz_pmmt_wl5.alt - array_altaz_pmmt_wl10.alt

plt.clf()
plt.axis([20,90,0,3])
plt.plot(array_altaz_pmmt_wl10.alt.degree, alt_4min5.arcsec, 'b-')
plt.plot(array_altaz_pmmt_wl10.alt.degree, alt_4min7.arcsec, 'g-')
plt.plot(array_altaz_pmmt_wl10.alt.degree, alt_4min10.arcsec, 'm-')
plt.xlabel('Elevation, degrees')
plt.ylabel('Atmospheric dispersion, arcsec')
plt.text(35, 2.7, '400 to 1000 nm', color='magenta')
plt.text(35, 2.5, '400 to 700 nm', color='green')
plt.text(35, 2.3, '400 to 500 nm', color='blue')
plt.text(70, 2.7, 'MMTO 0.72 bar', color='black')
plt.savefig('elev_dispersion.pdf')
plt.show(block=False)

disp_table = Table([array_altaz_pmmt_wl10.alt.degree, alt_4min5.arcsec, alt_4min7.arcsec, alt_4min10.arcsec], names=('elevation', 'disp_400_500', 'disp_400_700', 'disp_400_1000'))

disp_table.write('elev_dispersion.dat', format='ascii')
disp_table.write('elev_dispersion.csv', format='csv')



