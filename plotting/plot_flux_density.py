import numpy as np

from matplotlib.offsetbox import OffsetImage, AnnotationBbox
import matplotlib.patches as mpatches
#matplotlib.rc_file_defaults()
plt.style.use(['bmh','SPIworkflow/spi.mplstyle'])

### Plot received flux density as a function of distance from the star
###
#plt.style.use(['bmh', '/home/torres/Dropbox/python/styles/paper.mplstyle'])

################################
# Super-Alfvénic regions (M_A > 1): semi-transparent band plus a label
SUPER_ALFVENIC_COLOR = 'tab:purple'
SUPER_ALFVENIC_ALPHA = 0.25

def super_alfvenic_spans(x, M_A, log_x=False):
    """Return the (left, right) x-limits of every contiguous region with M_A > 1.

    M_A has either the length of x or a single element (B_PL study, where M_A
    does not depend on the swept planetary field). Region edges are placed
    halfway between the last sub-Alfvénic and the first super-Alfvénic point
    (geometric midpoint for a logarithmic x-axis).
    """
    x = np.asarray(x, dtype=float)
    M_A = np.asarray(M_A, dtype=float).ravel()
    sup = np.full(len(x), M_A[0] > 1) if M_A.size == 1 else (M_A > 1)
    steps = np.diff(np.concatenate(([0], sup.astype(int), [0])))
    starts, ends = np.where(steps == 1)[0], np.where(steps == -1)[0]

    def mid(a, b):
        return np.sqrt(a * b) if (log_x and a > 0 and b > 0) else 0.5 * (a + b)

    spans = []
    for s, e in zip(starts, ends):     # e is exclusive
        left = x[0] if s == 0 else mid(x[s - 1], x[s])
        right = x[-1] if e == len(x) else mid(x[e - 1], x[e])
        spans.append((left, right))
    return spans

def shade_super_alfvenic(ax, spans, x):
    """Shade each super-Alfvénic region and draw a solid vertical line at every
    sub/super-Alfvénic boundary (not at the ends of the grid)."""
    for left, right in spans:
        ax.axvspan(left, right, facecolor=SUPER_ALFVENIC_COLOR,
                   alpha=SUPER_ALFVENIC_ALPHA, lw=0, zorder=0.5)
        for edge in (left, right):
            if edge not in (x[0], x[-1]):
                ax.axvline(x=edge, color='indigo', lw=2, zorder=0.6)

def label_super_alfvenic(ax, spans):
    """Write SUPER-ALFVÉNIC in the visible part of each region. Call it after
    the final x-limits are set. Wide regions get horizontal text, narrow ones
    vertical text; regions narrower than 2% of the axis are not labelled."""
    xmin, xmax = ax.get_xlim()
    log_x = ax.get_xscale() == 'log'
    f = np.log10 if log_x else (lambda v: v)
    for left, right in spans:
        lo, hi = max(left, xmin), min(right, xmax)
        if hi <= lo:
            continue
        frac = (f(hi) - f(lo)) / (f(xmax) - f(xmin))
        if frac < 0.02:
            continue
        xc = 10**((f(lo) + f(hi)) / 2) if log_x else (lo + hi) / 2
        horizontal = frac > 0.3
        ax.text(xc, 0.5, 'SUPER-ALFVÉNIC', transform=ax.get_xaxis_transform(),
                rotation=0 if horizontal else 90, ha='center', va='center',
                fontsize=16 if horizontal else 14, fontweight='bold',
                color='indigo', clip_on=True, zorder=5,
                bbox=dict(facecolor='white', alpha=0.6, edgecolor='none', pad=2))

################################
# lw, PLOT_MA, plotout taken as defined in __init__.py
lw = LW

# Kepler's third law, with d_orb_mark in units of R_star, 
# so that period_mark is in days.
#
period_mark = np.array([1, 10, 30, 60, 100, 200, 500, 1000, 2000])
d_orb_mark = (period_mark/yr)**(2/3) * (M_star/M_sun)**(1/3) * (au/R_star)

# Plotting is different, depending on the "STUDY" case
if STUDY == 'D_ORB':
    x = d_orb / R_star # (distance array, in units of R_star)
elif STUDY == 'M_DOT':
    x = M_star_dot_arr # (M_star_dot_arr array, in units of M_dot_sun)
elif STUDY == 'B_PL':
    x = B_planet_arr # (B_planet_arr array, in Gauss )

if (STUDY == 'D_ORB') or (STUDY == 'M_DOT'):
    if PLOT_M_A == True:
        figure=plt.figure(figsize=(8,11))
        ax0 = plt.subplot2grid((3,1),(0,0),rowspan=1,colspan=1)
        ax2 = plt.subplot2grid((3,1),(1,0),rowspan=2,colspan=1)
        ax0.plot(x, M_A, color='k', lw=lw)
        ax0.set_ylabel(r"$M_A$")
        ax0.set_facecolor("white")
    else:
        figure=plt.figure(figsize=(8,7.5))
        ax2 = plt.subplot2grid((1,1),(0,0),rowspan=1,colspan=1)
        ax2.set_facecolor("white")             
        
    ax2.set_facecolor("white")	
    
elif STUDY == 'B_PL':
    figure=plt.figure(figsize=(8,7.5))
    ax2 = plt.subplot2grid((1,1),(0,0),rowspan=1,colspan=1)
    ax2.set_facecolor("white")	


y_min = Flux_r_S_min # minimum flux (array), Saur/Turnpenney model
y_max = Flux_r_S_max # maximum flux (array)
y_inter = Flux_r_S_inter
y_min_reconnect = Flux_reconnect_min
y_max_reconnect = Flux_reconnect_max
y_inter_reconnect = Flux_reconnect_inter
y_min_Z = Flux_r_S_Z_min # minimum flux (array), Zarka model
y_max_Z = Flux_r_S_Z_max # maximum flux (array)
  
y_min_sb = Flux_sb_min
y_max_sb = Flux_sb_max
y_inter_sb = Flux_sb_inter 

indices_Flux_larger_rms = np.argwhere(Flux_r_S_min > 3*RMS)
indices_Flux_smaller_rms = np.argwhere(Flux_r_S_max < 3*RMS)
if indices_Flux_larger_rms.size > 0:
    x_larger_rms = x[indices_Flux_larger_rms[0]]
    x_larger_rms=x_larger_rms[0]
    x_larger_rms="{:.2f}".format(x_larger_rms)    
    x_larger_rms=str(x_larger_rms)      
    
    x_last_larger=x[indices_Flux_larger_rms[-1]]
    x_last_larger=x_last_larger[0]
    x_last_larger="{:.2f}".format(x_last_larger)    
    x_last_larger=str(x_last_larger)
    
    x_larger_rms=x_larger_rms+' , '+x_last_larger
else:
    x_larger_rms=np.nan
    x_larger_rms=str(x_larger_rms)


if indices_Flux_smaller_rms.size > 0:
    x_smaller_rms = x[indices_Flux_smaller_rms[0]]
    x_smaller_rms=x_smaller_rms[0]
    x_smaller_rms="{:.2f}".format(x_smaller_rms)    
    x_smaller_rms=str(x_smaller_rms)      
    
    x_last_smaller=x[indices_Flux_smaller_rms[-1]]
    x_last_smaller=x_last_smaller[0]
    x_last_smaller="{:.2f}".format(x_last_smaller)    
    x_last_smaller=str(x_last_smaller)
    
    x_smaller_rms=x_smaller_rms+' , '+x_last_smaller
else:
    x_smaller_rms=np.nan
    x_smaller_rms=str(x_smaller_rms)


ax2.fill_between(x, y_min, y_max,color="orange", alpha=0.7)
ax2.fill_between(x, y_min_reconnect, y_max_reconnect,color="blue", alpha=0.7)
ax2.fill_between(x, y_min_sb, y_max_sb,color="green", alpha=0.7)
ax2.plot(x,y_inter,color='black',lw=1.5)
ax2.plot(x,y_inter_reconnect,color='black',lw=1.5)
ax2.plot(x,y_inter_sb,color='black',lw=1.5)


if STUDY == 'D_ORB':
    ax2.set_yscale('log') 
    # Draw vertical line at nominal orbital separation of planet
    xnom = r_orb/R_star
    
    #xlabel=r"Distance / Stellar radius"
    xlabel=r"Orbital separation / Stellar radius"
    if PLOT_M_A == True:
        ax0.axvline(x = xnom, ls='--', color='k', lw=2)
    ax2.axvline(x = xnom, ls='--', color='k', lw=2)
    ax2.set_xlabel(xlabel,fontsize=20)
    ax2.set_xlim(1,d_orb_max)
    ax1 = ax2.twiny()
    ax1.set_xlabel(r"Orbital period (days)")
    
    if Bfield_geom_arr[ind] == 'pfss': 
        # ax2.axvline(x = R_SS, ls='--', color='k', lw=2)
        #ax2.axvspan(x[0], R_SS, facecolor='grey', alpha=0.5,hatch='x')
        ax2.axvspan(x[0], R_SS, facecolor='gray', alpha=0.7)
    def tick_function(X):
        V = spi.Kepler_P(M_star/M_sun,X*R_star/au)
        return ["%.1f" % z for z in V]
    xtickslocs = ax2.get_xticks()    
    new_tick_locations=xtickslocs[1:-1]

    ax1.set_xlim(ax2.get_xlim())
    ax1.set_xticks(new_tick_locations)
    ax1.set_xticklabels(tick_function(new_tick_locations))

elif STUDY == 'M_DOT':
    ax2.set_xscale('log') 
    ax2.set_yscale('log') 
    xnom = M_star_dot
    xlabel = r"Mass Loss rate [$\dot{M}_\odot$]"
    # Draw vertical line at nominal mass loss rate of the star
    ax2.axvline(x = xnom, ls='--', color='k', lw=2)
    ax2.set_xlabel(xlabel,fontsize=20)
    ax2.set_xlim([x[0],x[-1]])

    
elif STUDY == 'B_PL':
    ax2.set_yscale('log'); 
    #xnom = B_planet_Sano
    xnom = Bplanet_field
    xlabel = r"Planetary magnetic field [Gauss]"
    # Draw vertical line at the reference planetary magnetic field
    ax2.axvline(x = xnom, ls='--', color='k', lw=2)
    ax2.set_xlabel(xlabel,fontsize=20)
    ax2.set_xlim([x[0],x[-1]])
    
if (STUDY == 'D_ORB') or (STUDY == 'M_DOT'):
    if PLOT_M_A == True:
        ax0.set_yscale('log')                
        # Draw vertical line at the nomimal value of the x-axis
        ax0.axvline(x = xnom, ls='--', color='k', lw=2)
        if STUDY == 'M_DOT':
            ax0.set_xscale('log')
            if LIMS_MA == True:
                ax0.set_ylim((LIM_MA_LOW, LIM_MA_HIGH))
 

ax2.set_ylim([1.001e-2,1e3])

ax2.set_ylabel(r"Flux density [mJy]")

orange_patch = mpatches.Patch(color='orange', label='Alfvén wing')
blue_patch = mpatches.Patch(facecolor='blue',label='Reconnection')
green_patch = mpatches.Patch(facecolor='green',label='Stretch and break')


if STUDY == "D_ORB":
    label_location='upper right'       
    bpl_label = r'B$_{pl} = $' + "{:.2f}".format(Bplanet_field) + ' G'
    tc_label = r'T$_{c} = $' + "{:.1f}".format(T_corona/1e6) + ' MK'
    #ax2.text(d_orb_max*0.15,1.5e-2,
    ax2.text(d_orb_max*0.65,3e1,
              bpl_label + '\n' + tc_label,
              fontsize=16,
              bbox=dict(facecolor='white', alpha=1, edgecolor='white'))
    



elif STUDY == "M_DOT":
    if magnetized_pl_arr[ind1]:
        bpl_label = r'B$_{pl} = $' + "{:.2f}".format(Bplanet_field) + ' G'
    else:
        bpl_label = r'B$_{pl} = $' + '0 G'

    tc_label = r'T$_{c} = $' + "{:.1f}".format(T_corona/1e6) + ' MK'
    ax2.text(0.015*M_DOT_MAX,3e1,
              bpl_label + '\n' + tc_label,
              fontsize=16,
              bbox=dict(facecolor='white', alpha=1, edgecolor='white'))

    label_location = 'upper right'
        
elif STUDY == "B_PL":  
    ax2.text(0.1, 1.05e1, r'T$_{c} = $'+"{:.1f}".format(T_corona/1e6)+' MK', fontsize = 16,bbox=dict(facecolor='white', alpha=0,edgecolor='white'))
    label_location='upper left'   
ax2.legend(handles=[green_patch,blue_patch,orange_patch],loc=label_location,fontsize=16,facecolor='white',edgecolor='white', framealpha=1)

if STUDY == "B_PL" and xnom<1: 
    ax2.set_xlim([0,1])


"""
#Draw also Alfven radial Mach number
draw_M_A_radial = 0
if draw_M_A_radial:
    ax12 = ax1.twinx() #instantiate 2nd axes that shares the same x-axis
    ax12.set_ylim([-3,0])
    color = 'tab:blue'            
    ax12.set_ylabel('')
    ax12.plot(x, np.log10(M_A_radial), color=color, lw=lw)
    ax12.set_ylabel(r"${\rm log} (M_{A, \rm radial})$", color=color)
    ax12.tick_params(axis='y', labelcolor=color)
""" 

# Draw 3*RMS upper limit?
if DRAW_RMS == True:
    ax2.axhline(y = 3*RMS, ls='-.', color='grey', lw=2)

# Draw a little Earth at the planet position for visualization purposes?
'''
if (DRAW_EARTH == True) and (STUDY == 'D_ORB'):
    paths = ['./pics/earth.png']
    x_earth = [r_orb / R_star]
    y = [3*RMS]
    for x0, y0, path in zip(x_earth, y, paths):
        ab_earth = AnnotationBbox(spi.getImage(path), (x0, y0), frameon=False)
        ax2.add_artist(ab_earth)  
'''                 
if (DRAW_EARTH == True) and ((STUDY == 'M_DOT') or (STUDY == 'D_ORB')):
    paths = ['./pics/earth.png']
    x_earth = [xnom]
    y = [3*RMS]
    ax2.axvline(x=x_earth, color='grey',lw=2,ls='--')
    for x0, y0, path in zip(x_earth, y, paths):
        ab_earth = AnnotationBbox(spi.getImage(path), (x0, y0), frameon=False)
        ax2.add_artist(ab_earth)  
    
#Print out relevant input and output parameters, including the expected flux received at Earth 
# from the SPI at the position of the planet
# To this end, first find out the position of the planet in the distance array
d_diff = np.abs((d_orb - r_orb) / R_star)
loc_pl = np.where(d_diff == d_diff.min())
#if STUDY == 'D_ORB':


# Print in the graph the value of the planetary magnetic field, in units of bfield_earth
if STUDY == 'B_PL':
    B_planet_ref = round(float(B_planet_Sano[0] /(bfield_earth * Tesla2Gauss) ), 2) 
else:
    B_planet_ref = round(float(B_planet_arr[loc_pl][0] / (bfield_earth*Tesla2Gauss) ), 2) 

# 
x_superalfv='nan'
superalfv_spans = []
if any(ind > 1 for ind in M_A):
    #print('The planet enters super-Afvénic regime')
    # x_superalfv (first super-Alfvénic point) is written to the TXT output
    # and used by colormap_mdot.py
    M_A_superalfv_arr=np.where(M_A >1)
    M_A_superalfv_ind=M_A_superalfv_arr[0]
    M_A_superalfv_ind=M_A_superalfv_ind[0]
    x_superalfv=x[M_A_superalfv_ind]
    # Shade every super-Alfvénic region (there can be more than one)
    superalfv_spans = super_alfvenic_spans(x, M_A, log_x=(ax2.get_xscale() == 'log'))
    shade_super_alfvenic(ax2, superalfv_spans, x)
    if PLOT_M_A == True and STUDY != 'B_PL':
        shade_super_alfvenic(ax0, superalfv_spans, x)
    #print(f'For the study {STUDY}, planet enters a superalfvénic regime at value {STUDY}',x_superalfv)




if Exoplanet=='YZCet b Model A' or Exoplanet=='YZCet b Model B':
    if (STUDY == 'M_DOT') :
        ax2.axvline(x = 0.25, ls='--', color='k', lw=2)
        ax2.axvline(x = 5, ls='--', color='k', lw=2)
    if (STUDY == 'B_PL') :
        ax2.text(1.2,3e-3,'Model '+Exoplanet[-1])
        ax2.set_xlim([0,4])

secax = ax2.secondary_yaxis('right', functions=(spi.identity,spi.identity))


if Exoplanet=='Proxima b kavanagh'and STUDY=='D_ORB':
    ax2.set_xlim([1,140])


common_string = "{:.1f}".format(B_star) + "G" + "-Bplanet" +'['+"{:.3f}".format(Bplanet_field)+']' + "G" + '-'+"{:.1e}".format(BETA_EFF_MIN)+'-'+"{:.1e}".format(BETA_EFF_MAX)+'-'+'T_corona'+str(T_corona/1e6)+'MK'+'SPI_at_'+str(R_ff_in/R_star)+'R_star'             

   
outfile =  STUDY +  "_" + str(Exoplanet.replace(" ", "_")) + geometry + common_string   
# Variable to send output to files (PLOTOUT= True), or show them in
# the terminal (PLOTOUT = False) 
if freefree == True:
    outfile = outfile + '_freefree'


# The M_A panel uses the same x range as the flux panel (it is never set
# otherwise, so lines outside the range widened it and the panels did not align)
if PLOT_M_A == True and STUDY != 'B_PL':
    ax0.set_xlim(ax2.get_xlim())

# Label the super-Alfvénic regions now that the x-limits are final
label_super_alfvenic(ax2, superalfv_spans)

if PLOTOUT == True:
    plt.tight_layout()
    outfilePDF = os.path.join(FOLDER + '/FLUX_PDF/' +'Flux_'+outfile+ ".pdf")
    plt.savefig(outfilePDF, bbox_inches='tight')
    outfilePNG = os.path.join(FOLDER + '/FLUX_PNG/' +'Flux_'+outfile +".png")
    plt.savefig(outfilePNG, bbox_inches='tight')
    plt.close()
else:
    plt.tight_layout()
    plt.show()
    
   

df_alfven = pd.DataFrame({
     STUDY: x,
    'FLUX': y_inter
})  
df_alfven.to_csv(FOLDER + '/CSV/' +outfile+'_alfven_wing_model.csv')

df_reconnect = pd.DataFrame({
    STUDY: x,
    'FLUX': y_inter_reconnect
})  
df_reconnect.to_csv(FOLDER + '/CSV/' +outfile+'_reconnection_model.csv')  


df_sb = pd.DataFrame({
    STUDY: x,
    'FLUX': y_inter_sb
})  
df_sb.to_csv(FOLDER + '/CSV/' +outfile+'_sb_model.csv')  
