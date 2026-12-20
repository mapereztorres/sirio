import os
import pandas as pd
import numpy as np
import SPIworkflow.SPIutils as spi
from setup import *
from SPIworkflow.constants import *


# Columns of the input table that can be used to select targets: (label, unit)
FILTER_COLUMNS = {'d_star(pc)': ('d_star', 'pc'),
                  'p_orb(days)': ('P_orb', 'd'),
                  'bfield_star(gauss)': ('B_star', 'G')}

def filter_data(data, ranges):
    """
    Select the targets whose values lie within the given ranges.

    Returns
    -------
    data : pandas.Dataframe
        The selected targets (same index as the input)

    Parameters
    ----------
    data : pandas.Dataframe
        Input table
    ranges : dict
        {column: (min, max)}, with the columns in FILTER_COLUMNS. A limit set to
        None is not applied; limits are inclusive. If a limit is set on a column,
        targets with an empty value in that column are left out.

    A summary of the targets read, kept and left out (with the reason) is printed.
    """
    keep = pd.Series(True, index=data.index)
    reasons = {idx: [] for idx in data.index}
    for col, (vmin, vmax) in ranges.items():
        if vmin is None and vmax is None:
            continue
        label, unit = FILTER_COLUMNS[col]
        values = pd.to_numeric(data[col], errors='coerce')
        for idx, v in values.items():
            if np.isnan(v):
                reasons[idx].append(f'{label} not given')
            elif vmin is not None and v < vmin:
                reasons[idx].append(f'{label} = {v:g} {unit} < {vmin:g} {unit}')
            elif vmax is not None and v > vmax:
                reasons[idx].append(f'{label} = {v:g} {unit} > {vmax:g} {unit}')
        keep &= pd.Series({idx: not reasons[idx] for idx in data.index})

    n_out = int((~keep).sum())
    if any(vmin is not None or vmax is not None for vmin, vmax in ranges.values()):
        print(f'Target selection: {len(data)} targets read, {len(data) - n_out} kept, {n_out} left out')
        for idx in data.index[~keep]:
            print(f"    {data.loc[idx, 'planet_name']}: {'; '.join(reasons[idx])}")
    return data[keep]


def get_spi_data(infile_data='./INPUT/table.csv', out_latex=True, outfile='latex_table.tex'):
    """
    Read in the input table of targets and select them (D_STAR_RANGE,
    P_ORB_RANGE and B_STAR_RANGE in setup.py)

    Returns
    -------
    data : pandas.Dataframe
        The selected targets

    latex_table.tex: Latex table 
        Latex table of the data pandas.Dataframe (optional)

    Parameters
    ----------
    infile_data : string (optional)
        location to read in the data

    out_latex : Boolean (optional)
        If True, create table

    outfile   : string (optional)
        Name of the output latex table
    """
    # Read in data file using pandas
    df = pd.read_csv(infile_data)
    if 'radius_planet(r_earth)' not in df:
        df['radius_planet(r_earth)']=''
    print('infile_data: ', infile_data)
    df2 = df[["planet_name", "star_name",  
        "d_star(pc)", "radius_star(r_sun)", "mass_star(m_sun)", "p_rot(days)", "bfield_star(gauss)", 
        "radius_planet(r_earth)", "mass_planet(m_earth)",
        "p_orb(days)", "a(au)","T_corona(MK)","mdot(mdot_sun)","eccentricity"]].copy()

    # Total surface field of the star (optional column; see setup.py)
    if 'bfield_surface(gauss)' in df.columns:
        df2['bfield_surface(gauss)'] = df['bfield_surface(gauss)']

    # Planetary magnetic field given in the table (B_planet_law = 'bfield_input')
    if B_planet_law == 'bfield_input':
        if 'B_pl(G)' not in df.columns:
            raise ValueError("B_planet_law = 'bfield_input' requires a 'B_pl(G)' column in the input table.")
        df2['B_pl(G)'] = df['B_pl(G)']

    # Select targets
    data = filter_data(df2, {'d_star(pc)': D_STAR_RANGE,
                             'p_orb(days)': P_ORB_RANGE,
                             'bfield_star(gauss)': B_STAR_RANGE}).copy()

    # Create column with cyclotron freq, in GHz
    data['freq_cycl(ghz)'] = data['bfield_star(gauss)']*2.8e-3

    data.reset_index(inplace=True)

    # Generate also latex_table? out_latex==True => Return. It will truncate 
    if out_latex==True:
        open('./OUTPUT/latex_table.tex', 'a').close()
        with open('./OUTPUT/latex_table.tex', 'w') as tf:
            tf.write(data.to_latex(index=False))
        #print(data.to_latex(index=False))

    return data

def create_data_tables(infile_data='./INPUT/SPI-targets.csv'):
    """
    Read in an input table with stars and, optional, planets, and
    creates two tables: one including targets hosting planets, and another
    one with targets that do not host planets.

    Returns
    -------
    df_planets : pandas.Dataframe
         It contains the targets with planets 

    df_no_planets : pandas.Dataframe
         It contains the targets without planets 

    outfile_planets: File, for the moment, it's fixed:  'StarTable-CARMENES_only_planets.csv')

    outfile_no_planets: File, for the moment, it's fixed:  'StarTable-CARMENES_no_planets.csv')

    Parameters
    ----------
    infile_data : string (optional)
        location to read in the data

    """

    # Create OUTPUT directory for keeping output from code.
    outdir = 'OUTPUT'
    try:
        os.mkdir(outdir)
        print('Directory', outdir, 'created.\n')
    except FileExistsError:
        print('Directory', outdir, 'already exists.\n')

    df = pd.read_csv(infile_data)
    # Copy Dataframes to generate two tables: one for sources with planets,
    # and a second one for sources not hosting planets
    df_planets=df.copy()
    df_planets=df_planets.dropna(subset=['planet_name'], inplace=False)

    df_no_planets = df.copy()
    df_no_planets = df_no_planets[df_no_planets['planet_name'].isnull()]

    # Create CARMENES tables for targets with planets only, and with no planets,
    # unless they already exist
    # 
    outfile_planets = os.path.join(outdir, 'StarTable-CARMENES_only_planets.csv')
    outfile_no_planets = os.path.join(outdir, 'StarTable-CARMENES_no_planets.csv')

    if os.path.exists(outfile_planets): 
        print(f'File {outfile_planets} already exists. I will not overwrite it.\n')
    else:
        print(f'Creating table file: {outfile_planets}.\n')
        df_planets.to_csv(outfile_planets)

    if os.path.exists(outfile_no_planets): 
        print(f'File {outfile_no_planets} already exists. I will not overwrite it.\n')
    else:
        print(f'Creating table file: {outfile_no_planets}.\n')
        df_no_planets.to_csv(outfile_no_planets)

    return outdir, df_planets, df_no_planets 

def load_target(data, indi):
    """Loads data for each target in input data frame
    OUTPUT:
    INPUT: 
    """
    starname=data['star_name'][indi]
    d      = data['d_star(pc)'][indi] * pc               # Distance to stellar system , in  cm
    R_star = data['radius_star(r_sun)'][indi] * R_sun    # Stellar radius in cm
    M_star = data['mass_star(m_sun)'][indi] * M_sun      # Stellar mass in g,
    P_rot_star = float(data['p_rot(days)'][indi]) * day  # Rotation period  of star, in sec
    B_star = data['bfield_star(gauss)'][indi]            # Stellar surface magnetic field at the Equator, in Gauss

    # Read info for planets in table
    #if source_data == './INPUT/SPI-targets.csv' or source_data == './INPUT/table.csv':
        # Planet - 
    Exoplanet = data['planet_name'][indi]
    Mp = float(data['mass_planet(m_earth)'][indi])*M_earth # Planetary mass, in grams
    #if pd.isna(Mp): # If there is no mass value, use mass * sin(i)
    #    Mp = data['mass_sini'][indi] * M_earth 
    Rp = data['radius_planet(r_earth)'][indi]
    if pd.isna(Rp): 
        # Rp - as in Mueller+2019. Better than Zeng+2016 for Mp >~ 4 M_Earth
        Rp = spi.Rp_Mueller(data['mass_planet(m_earth)'][indi])
        #Rp_Zeng = spi.Rp_Zeng(data['mass_planet(m_earth)'][indi])
        print(f'Estimated planet radius from Mueller+2019: {Rp:.2f} R_Earth')
        #print(f'Estimated planet radius from Zeng+2016: {Rp_zeng}')
    Rp *= R_earth # Planetary radius, in cm
    r_orb  = data['a(au)'][indi] * au   # orbital distance, in cm
    P_orb = data['p_orb(days)'][indi] # orbital period of planet, in days
    if pd.isna(r_orb): 
        r_orb = spi.Kepler_r(M_star/M_sun, P_orb) * au
    eccentricity=data['eccentricity'][indi]
    #else:
        # If no planet, set exoplanet as Earth, and semi-major axis = 0.2 * au 
    #    Exoplanet = 'Earth'
    #    Mp = M_earth # Planetary mass, in grams
    #    Rp = R_earth # Planetary radius, in cm
    #    r_orb  = 0.1 * au    # orbital distance, in cm
    #    eccentricity=0
    #    P_orb = spi.Kepler_P(data['mass_star(m_sun)'][indi], 0.2)   #orbital period of planet, in days

    # compute periastron (q) and apoastron (Q), in cm
    q = (1 - eccentricity) * r_orb 
    Q = (1 + eccentricity) * r_orb

    return starname,d, R_star, M_star, P_rot_star, B_star, Exoplanet, Mp, Rp, r_orb, P_orb,eccentricity, q, Q


class table_lists:
    def __init__(self):
        self.planet_name_list=[]
        self.star_name_list=[]
        self.d_star_list=[]
        self.mass_star_list=[]
        self.radius_star_list=[]
        self.p_rot_list=[]
        self.bfield_star_list=[]
        self.a_list=[]
        self.p_orb_list=[]
        self.eccentricity_list=[]
        self.q_list=[]
        self.Q_list=[]
        self.mass_planet_list=[]
        self.radius_planet_list=[]
        self.T_cor_list=[]
        self.m_dot_list=[]
        self.nu_pl_list=[]
        self.nu_cycl_list=[]
        self.rho_pl_list=[]
        self.B_pl_list=[]
        self.B_sw_list=[]
        self.v_alf_list=[]
        self.M_A_list=[]
        self.Flux_r_S_Z_min_list=[]
        self.Flux_r_S_Z_max_list=[]
        self.P_Bpl_list=[]
        self.P_dyn_list=[]
        self.P_th_list=[]
        self.P_Bsw_list=[]
        self.Rmp_list=[]
    def add_values(self,planet_name,star_name,d_star,mass_star,radius_star,p_rot,bfield_star,a,p_orb,eccentricity,q,Q,mass_planet,radius_planet,T_cor,m_dot,nu_pl,nu_cycl,rho_pl,B_pl,B_sw,v_alf,M_A,Flux_r_S_Z_min,Flux_r_S_Z_max,P_Bpl,P_dyn,P_th,P_Bsw,Rmp):
        self.planet_name_list.append(planet_name)
        self.star_name_list.append(star_name)
        self.d_star_list.append(d_star)
        self.mass_star_list.append(mass_star)
        self.radius_star_list.append(radius_star)
        self.p_rot_list.append(p_rot)
        self.bfield_star_list.append(bfield_star)
        self.a_list.append(a)
        self.p_orb_list.append(p_orb)
        self.eccentricity_list.append(eccentricity)
        self.q_list.append(q)
        self.Q_list.append(Q)
        self.mass_planet_list.append(mass_planet)
        self.radius_planet_list.append(radius_planet)
        self.T_cor_list.append(T_cor)
        self.m_dot_list.append(m_dot)
        self.nu_pl_list.append(nu_pl)
        self.nu_cycl_list.append(nu_cycl)
        self.rho_pl_list.append(rho_pl)
        self.B_pl_list.append(B_pl)
        self.B_sw_list.append(B_sw)
        self.v_alf_list.append(v_alf)
        self.M_A_list.append(M_A)
        self.Flux_r_S_Z_min_list.append(Flux_r_S_Z_min)
        self.Flux_r_S_Z_max_list.append(Flux_r_S_Z_max)
        self.P_Bpl_list.append(P_Bpl)
        self.P_dyn_list.append(P_dyn)
        self.P_th_list.append(P_th)
        self.P_Bsw_list.append(P_Bsw)
        self.Rmp_list.append(Rmp)
