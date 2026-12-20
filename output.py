from SPIworkflow.constants import *

# class to handle output to file
class OutputWriter:
    def __init__(self, outfileTXT):
        self.outfileTXT = outfileTXT
    
    def write_parameters(self, T_corona, M_star_dot, mu, d, R_star, M_star, P_rot_star, B_star,
        Exoplanet, Rp, Mp, r_orb, P_orb, 
        nominal_index, M_star_dot_loc, n_base_corona, nu_plasma_corona, gyrofreq,
        Flux_r_S_min, Flux_r_S_max, rho_sw, n_sw_planet, v_sw_base, Flux_r_S_Z_min,
        Flux_r_S_Z_max, v_sw, v_rel, v_alf, M_A, B_sw,Bplanet_field, Rmp, R_planet_eff,x_larger_rms,x_smaller_rms,STUDY,
        Omega_min, Omega_max,R_planet_eff_normalized,x_superalfv,Flux_r_S_inter_planet,Flux_reconnect_inter_planet,Flux_sb_inter_planet):
        # Value at the nominal parameters: nominal_index is the index of the nominal
        # value in the grid of the study (D_ORB, M_DOT or B_PL). Arrays that do not
        # depend on the swept parameter have a single element.
        def at_nominal(a):
            a = np.ravel(a)
            return a[0] if a.size == 1 else a[nominal_index]


        with open(self.outfileTXT, 'w') as f:
             f.write('# INPUT PARAMETERS:               ########\n') 
             f.write('#                                 ########\n') 
             f.write('# GENERIC (fixed for all targets) ########\n') 
             f.write('#                                 ########\n') 
             f.write('T_corona                 = {0:.3e} K\n'.format(T_corona))
             f.write('Stellar wind mass loss rate = {0:.3f} Sun mass loss rate\n'.format(M_star_dot))
             f.write('mean molecular weight    = {0:.2f}\n'.format(mu))
             #f.write('mu_0 [mks units] = {0:.0e}\n \n'.format(mu_0))
             f.write('#                                 ########\n') 
             f.write('# STAR:                           ########\n') 
             f.write('#                                 ########\n') 
             #f.write('B_star = {0:.0f} G; B_planet = {1:.0f} G\n'.format(B_star, Bp[loc_pl][0]))
             f.write('Distance to star         = {0:.2f} pc\n'.format(d/pc))
             f.write('Stellar radius           = {0:.3f} Rsun\n'.format(R_star/R_sun))
             f.write('Stellar mass             = {0:.3f} Msun\n'.format(M_star/M_sun))
             f.write('Stellar rotation period  = {0:.3f} days\n'.format(P_rot_star/day))
             f.write('Stellar magnetic field   = {0:.2f} Gauss\n'.format(B_star))
             f.write('#                                 ########\n') 
             f.write('# PLANET:                         ########\n') 
             f.write('#                                 ########\n') 
             f.write('Exoplanet name           = {0} \n'.format(Exoplanet)) 
             f.write('Planetary radius         = {0:.3f} R_Earth\n'.format(Rp/R_earth))
             f.write('Planetary mass           = {0:.3f} M_Earth\n'.format(Mp/M_earth))
             f.write('Semimajor axis of orbit  = {0:.3f} au\n'.format(r_orb/au))
             f.write('Orbital period           = {0:.3f} days\n'.format(P_orb))
             #f.write('Stellar wind particle density at the base = {0:.0e} cm-3\n'.format(n_sw_base))
             f.write('#                                 ########\n') 
             f.write('#                                 ########\n') 
             f.write('# OUTPUT PARAMETERS:              ########\n')
             f.write('#                                 ########\n') 
             f.write('n_base_corona = {0:.3e} cm^-3\n'.format(n_base_corona[M_star_dot_loc][0]))
             f.write('nu_plasma_corona = {0:.2e} MHz\n'.format(nu_plasma_corona[M_star_dot_loc][0]/1e6))
             f.write('ECMI freq (fundamental) = {0:.0f} MHz\n'.format(gyrofreq/1e6))
             f.write('Flux_ST: ({0:.2e}, {0:.2e}) mJy\n'.format(at_nominal(Flux_r_S_min), at_nominal(Flux_r_S_max)))
             #f.write('Flux_Z: ({0:.2e}, {0:.2e}) mJy\n'.format(at_nominal(Flux_r_S_Z_min), at_nominal(Flux_r_S_Z_max)))
             f.write('rho_sw at r_orb: {0:.2e} \n'.format(at_nominal(rho_sw)))
             f.write('n_sw_planet at r_orb: {0:.2e} \n'.format(at_nominal(n_sw_planet)))
             f.write('n_sw_planet at base: {0:.2e} \n'.format(n_sw_planet[0]))
             f.write('v_sw at base of the wind: {0:.2e} \n'.format(v_sw_base))
             f.write('Flux_Z: ({0:.2e}, {0:.2e}) mJy\n'.format(at_nominal(Flux_r_S_Z_min), at_nominal(Flux_r_S_Z_max)))
             f.write('v_sw at the base of the wind: {0:.2e} \n'.format(v_sw_base))
             f.write('v_sw at r_orb: {0:.2e} \n'.format(at_nominal(v_sw)))
             f.write('v_sw(r_orb)/v_sw_base: {0:.2e} \n'.format(at_nominal(v_sw)/v_sw_base))
             f.write('v_rel at r_orb: {0:.2e} \n'.format(at_nominal(v_rel)))
             f.write('v_alf at r_orb: {0:.2e} \n'.format(at_nominal(v_alf)))
             f.write('M_A at r_orb: {0:.2e} \n'.format(at_nominal(M_A)))
             #f.write('v_rel/v_alf at r_orb: {0:.2e} \n'.format(at_nominal(v_rel)/at_nominal(v_alf)))
             f.write('B_sw at r_orb: {0:.2e} \n'.format(at_nominal(B_sw)))
             f.write('Magnetic field of the planet: {0:.2e} \n'.format(Bplanet_field))
             f.write('Rmp at r_orb: {0:.2e} \n'.format(at_nominal(Rmp)/Rp))
             f.write('R_planet_eff at r_orb: {0:.2e} \n'.format(at_nominal(R_planet_eff)/Rp))
             #f.write('value of  {0} where there is clear detection:  {1:.2e}\n'.format(STUDY,x_larger_rms))
             f.write('value of '+STUDY+' where there is clear detection: '+x_larger_rms+' \n')
             f.write('value of '+STUDY+' where there is a clear NON-detection: '+x_smaller_rms+' \n')
             f.write('minimum value of solid angle of the emission: {0:.2f} \n'.format(Omega_min))
             f.write('maximum value of solid angle of the emission: {0:.2f} \n'.format(Omega_max))
             f.write('Maximum magnetopause radius in planet units: {0:.2f} \n'.format(np.max(R_planet_eff_normalized)))
             f.write('value of '+STUDY+' where the planet enters super-Alfvénic regime: '+ str(x_superalfv)+' \n')
             f.write('Nominal flux (Alfvén wing model): '+ str(Flux_r_S_inter_planet)+' \n')
             f.write('Nominal flux (reconnection model): '+ str(Flux_reconnect_inter_planet)+' \n')
             f.write('Nominal flux (Stretch and break model): '+ str(Flux_sb_inter_planet)+' \n')
