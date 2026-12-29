#!python

# Operation of the MMT f/5 ADC

import numpy as np
import matplotlib.pyplot as plt

# from astropy.coordinates import (EarthLocation, SkyCoord, ICRS, FK5, AltAz,
#                                 Angle, Longitude)
from astropy.coordinates import Angle

import astropy.units as u
# from astropy.time import Time
from astropy.table import Table

degtorad = np.pi / 180.0

# These numbers for dispersion betw 400-700nm w/elevation, in arcsec,
# were calculated in atmo_dispersion.py, just use them as a lookup
# table here. It would have been a little easier to have it run
# from 90 to 30.
elev_array = np.array([30., 40., 50., 60., 70., 80., 90.])
disp_array = np.array([1.87, 1.29, 0.91, 0.63, 0.40, 0.19, 0.0])
# Reverse the sign of disp array so that it points down to lower alt
# this is what I think the ADC needs to do to counteract the atmosphere,
# blue light needs to be pushed down.  This means the arrow will point
# from red light to blue light, which is a little more intuitive since
# the effect is strong at the blue end of the spectrum.
disp_array = - disp_array
n_elev = len(elev_array)

# Sign of angles is positive CCW
# Call this the offset from zero to home ie location of
# home position
adc_west_home = 10.7
adc_east_home = 32.3
# do we add or subtract this, the offset from home to zero, which allows modeling a sign error
adc_west_offset = -10.7
adc_east_offset = -32.3
#  This can be hard to get right
# as in:    angle_set_w = angle_cmd_w + (adc_west_home - adc_west_offset)
# and then when you reverse the offset you add positive motion (CCW)
# to the prism

'''
Copied from adc_operation.txt

As described in the lab testing, the W prism went CW to home
and then reversed to zero, the E prism went CCW to home
and continued CCW to zero. But we now think those offsets
were the wrong sign.  So in the wrong-sign offsets,
home pos for W prism is at -10.7 deg (outside 0 to +90 range of motion),
home pos for E prism is -32.3 deg (inside 0 to -90 range).
So we think the correct-sign offsets would put
the home positions at +10.7 and +32.3 (this is home measured
relative to zero, which is different from "the amount the prism
offsets from home to zero.")

So in the correct-sign offsets, both are CW motion from
home to zero.  Imagine that the west prism had a tickmark
where at the correct zero position, the tickmark is up
(0 deg, 12 o'clock).  At the home position, the tickmark
is at ~11:40.  If the offset is applied the wrong way (CCW),
the tickmark is now at 11:20.  If we now command the prism
to +90 deg, it will go CCW by 90, and wind up at angle
90 + 2*10.7 = 111.4 deg. So the
  true angle_w = command + (home - offset),
where home=+10.7, offset=+10.7 for correct, -10.7 for wrong.
I think it might make more sense to look at it as
  true angle_w = command + (home + offset)
where home = 10.7, offset = -10.7 for correct, +10.7 for wrong,
because the correct offset is in the CW direction that I defined
as negative.

Similarly for the east prism, at its home position, the tickmark
is at ~11:00.  If the offset is applied the wrong way, CCW,
the tickmark is now at 10:00.  If we command the prism to -90 deg,
it will go CW by 90, and wind up at angle -90 + 2*32.3 = -25.4 deg.
  true angle_e = command + (home - offset),  
where home=+32.3, offset=+32.3 for correct, -32.3 for wrong.  
or perhaps better
  true angle_e = command + (home + offset), 
where home=+32.3, offset=-32.3 for correct, +32.3 for wrong. 

'''

max_adc_rot = 90.0
min_elevation = 30.0
# min_elevation = 33.0

# we think that adc dispersion is prop to sin(adc rot angle)
# if everything is working.  So dispconst allows converting
# between dispersion and sin(adc rot angle) to get the
# desired rot angle.  The factor 2 is for the sum of two prism
# dispersions
dispconst = disp_array[0] / (2.0 * np.sin(max_adc_rot * degtorad))

#####

## def plot_one_disp(axs, ix, iy, elev1, disp1, angle_cmd1, disp_alt1, disp_az1, label1):
def plot_one_disp(axs, iplot, elev1, disp1, angle_cmd1, disp_alt1, disp_az1, label1):
    xrad = 2.0
    yrad = 2.0
    xslit = 0.5
    yslit = 0.5
    ## ax_current = axs[ix, iy]
    ax_current = axs
    ax_current.axis([-xrad, +xrad, -yrad, +yrad])
    ax_current.plot([-xrad,+xrad],[-yslit,-yslit],'k--')
    ax_current.plot([-xrad,+xrad],[+yslit,+yslit],'k--')
    ax_current.plot([-xslit,-xslit],[-yrad,+yrad],'k--')
    ax_current.plot([+xslit,+xslit],[-yrad,+yrad],'k--')
    # ax_current.plot([0.0, 0.0], [0.0, disp1], 'b-')
    # ax_current.plot([0.0, disp_az1], [0.0, disp_alt1], 'r-')
    # ax_current.arrow(0.0, 0.0, 0.0, disp1, color='blue')
    # ax_current.arrow(0.0, 0.0, disp_az1, disp_alt1, color='red')
    ax_current.annotate("", xytext=(0.0, 0.0), xy=(0.0, disp1), arrowprops=dict(arrowstyle='->, head_length=0.22, head_width=0.11', color='blue'))
    ax_current.annotate("", xytext=(0.0, 0.0), xy=(disp_az1, disp_alt1), arrowprops=dict(arrowstyle='->, head_length=0.22, head_width=0.11', color='red'))
    ax_current.text(xrad*0.6, yrad*0.75, 'alt {0:3.0f}'.format(elev1), fontsize='small' )
    ax_current.text(xrad*0.6, yrad*0.5, 'ADC {0:4.1f}'.format(angle_cmd1), fontsize='small' )
    ax_current.tick_params(axis='both', which='major', labelsize='small')
    # ax_current.text(xrad*0.4,-yrad*0.8,label1)
    return axs

def plot_dispersions(elev_array, disp_array, angle_cmd, disp_alt, disp_az, label):
    xrad = 2.0
    yrad = 2.0
    xslit = 0.5
    yslit = 0.5
    ## fig, axs = plt.subplots(3, 3, sharex=True, sharey=True)
    ### assume elev array goes from 30 to 90 w/7 elements and set up
    ### order of plots so 90 deg is at top left
    ## iy_array = [0, 2, 1, 0, 2, 1, 0]
    ## ix_array = [2, 1, 1, 1, 0, 0, 0]
    nplot = len(elev_array)
    for i in range(nplot):
        iplot = 7-i
        # axs = plt.subplot(3, 3, iplot, sharex=True, sharey=True)
        axs = plt.subplot(3, 3, iplot)
        print("plotting figure ", i, " args ", elev_array[i], disp_array[i], angle_cmd[i], disp_alt[i], disp_az[i])
        ## tmp = plot_one_disp(axs, ix_array[i], iy_array[i], elev_array[i], disp_array[i], angle_cmd[i], disp_alt[i], disp_az[i], label)
        tmp = plot_one_disp(axs, iplot, elev_array[i], disp_array[i], angle_cmd[i], disp_alt[i], disp_az[i], label)
        if i==0:
            plt.xlabel('az, arcsec', fontsize='small')
            plt.ylabel('alt, arcsec', fontsize='small')
        #
    # plt.figtext(0.55, 0.27, "dispersion needed 400->700", color="blue")
    plt.figtext(0.55, 0.27, "dispersion needed 700->400nm", color="blue")
    plt.figtext(0.55, 0.22, "ADC dispersion effect", color="red")
    plt.figtext(0.55, 0.12, "offsets " + label)
    ## fig.savefig('disp_' + label + '.pdf')
    plt.savefig('disp_' + label + '.pdf')
    plt.savefig('disp_' + label + '.png')
    plt.clf()
    return
    
### 
def calc_dispersions(elev_array, disp_array, dispconst, adc_west_home, adc_east_home, adc_west_offset, adc_east_offset, sufx):
    degtorad = np.pi / 180.0
    ###
    disp_to_correct = disp_array

    sin_adc_desired = disp_to_correct / (dispconst * 2.0)
    cos_adc_desired = np.sqrt(1 - sin_adc_desired**2)
    adc_angle_desired = np.arcsin(sin_adc_desired) / degtorad

    angle_cmd_w = adc_angle_desired
    angle_cmd_e = -adc_angle_desired
    # This is where we deal with the offset and sign of offset,
    # but need to get the sign of the term right also
    # See above where I decided to make a + sign here, and
    # the sign of the correct offsets negative since they are CW
    angle_set_w = angle_cmd_w + (adc_west_home + adc_west_offset)
    angle_set_e = angle_cmd_e + (adc_east_home + adc_east_offset)

    # I believe that atmospheric dispersion causes the blue light
    # to be a little closer to zenith, so you want the ADC to push
    # blue light down more. 
    # I decided to negate disp_array above, so that
    # the normal-operation arrow points down.  This means blue light
    # is at the tip of the arrow, ie dispersion from 700 to 400 nm,
    # which is visually more representative since dispersion affects
    # the blue end of the spectrum mostly and we are probably guiding
    # in the red.  Note that I am sure about the alt direction, but
    # much less sure about the azimuth direction.
    disp_alt = dispconst * (np.sin(angle_set_w * degtorad) - np.sin(angle_set_e * degtorad))
    disp_az =  dispconst * (np.cos(angle_set_w * degtorad) - np.cos(angle_set_e * degtorad))

    # The desired disp should come out at the values: disp_to_correct and 0
    disp_alt_desired = dispconst * (np.sin(angle_cmd_w * degtorad) - np.sin(angle_cmd_e * degtorad))
    disp_az_desired =  dispconst * (np.cos(angle_cmd_w * degtorad) - np.cos(angle_cmd_e * degtorad))

    disp_table = Table([elev_array, disp_array, angle_cmd_w, angle_cmd_e, angle_set_w, angle_set_e, disp_alt, disp_az])
    
    fname_out1 = 'adc_model_' + sufx +'.dat'
    fname_out2 = 'adc_model_' + sufx +'.csv'
    disp_table.write(fname_out1, format="ascii", overwrite=True)
    disp_table.write(fname_out2, format="csv", overwrite=True)
    print("wrote table ", fname_out2)

    plot_dispersions(elev_array, disp_array, angle_cmd_w, disp_alt, disp_az, sufx)
    return disp_table


#####

disp_tab1 = calc_dispersions(elev_array, disp_array, dispconst, adc_west_home, adc_east_home, adc_west_offset, adc_east_offset, 'normal')
disp_tab2 = calc_dispersions(elev_array, disp_array, dispconst, adc_west_home, adc_east_home, -adc_west_offset, adc_east_offset, 'w_reverse')
disp_tab3 = calc_dispersions(elev_array, disp_array, dispconst, adc_west_home, adc_east_home, adc_west_offset, -adc_east_offset, 'e_reverse')
disp_tab4 = calc_dispersions(elev_array, disp_array, dispconst, adc_west_home, adc_east_home, -adc_west_offset, -adc_east_offset, 'both_reverse')







    
