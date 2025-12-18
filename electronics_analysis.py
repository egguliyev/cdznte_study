#!/usr/bin/env python3
"""
CdZnTe Pixel Detector Electronics Design Calculator
====================================================
Detector: 24×36 array, 0.33×0.33×2 mm³ pixels
Flux: 250 Mcps/mm²

This script calculates all critical parameters for front-end electronics design.
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy import constants

# =============================================================================
# DETECTOR PARAMETERS
# =============================================================================

class CdZnTeDetector:
    """CdZnTe pixel detector parameters and calculations."""
    
    def __init__(self):
        # Geometry
        self.pixel_pitch = 0.33e-3      # m (0.33 mm)
        self.pixel_width = 0.33e-3      # m
        self.thickness = 2e-3           # m (2 mm)
        self.n_pixels_x = 24
        self.n_pixels_y = 36
        self.n_pixels_total = self.n_pixels_x * self.n_pixels_y
        
        # Material properties (CdZnTe, Cd0.9Zn0.1Te)
        self.epsilon_r = 10.9           # Relative permittivity
        self.rho = 5.78e3               # Density kg/m³
        self.bandgap = 1.57             # eV
        self.pair_creation_energy = 4.64  # eV/pair (w-value)
        
        # Carrier transport properties
        self.mu_e = 1000e-4             # Electron mobility m²/(V·s) = 1000 cm²/(V·s)
        self.mu_h = 80e-4               # Hole mobility m²/(V·s) = 80 cm²/(V·s)
        self.tau_e = 3e-6               # Electron lifetime (s) = 3 µs
        self.tau_h = 1e-6               # Hole lifetime (s) = 1 µs
        self.mu_tau_e = self.mu_e * self.tau_e  # µτ product electrons
        self.mu_tau_h = self.mu_h * self.tau_h  # µτ product holes
        
        # Operating conditions
        self.bias_voltage = 1000        # V (cathode at -1000V, anode at 0V)
        self.electric_field = self.bias_voltage / self.thickness  # V/m
        
        # Flux parameters
        self.flux_density = 250e6       # counts/(s·mm²) = 250 Mcps/mm²
        
    def pixel_area(self):
        """Pixel area in m² and mm²."""
        return self.pixel_width**2, (self.pixel_width*1e3)**2
    
    def detector_area(self):
        """Total detector area."""
        area_m2 = self.n_pixels_x * self.n_pixels_y * self.pixel_width**2
        return area_m2, area_m2 * 1e6  # m², mm²
    
    def flux_per_pixel(self):
        """Photon flux per pixel in counts/s."""
        pixel_area_mm2 = (self.pixel_width * 1e3)**2
        return self.flux_density * pixel_area_mm2
    
    def time_between_events(self):
        """Average time between photon events per pixel."""
        return 1.0 / self.flux_per_pixel()
    
    def detector_capacitance(self):
        """
        Calculate pixel detector capacitance.
        
        Components:
        1. Bulk capacitance (parallel plate)
        2. Inter-pixel capacitance (fringing)
        3. Back-plane capacitance
        """
        eps_0 = constants.epsilon_0  # 8.854e-12 F/m
        
        # Bulk capacitance (parallel plate approximation)
        A = self.pixel_width**2
        C_bulk = eps_0 * self.epsilon_r * A / self.thickness
        
        # Inter-pixel capacitance (empirical, ~10-30% of bulk for small pixels)
        # More accurate: C_inter ≈ ε₀ × ε_r × perimeter × factor
        perimeter = 4 * self.pixel_width
        # Fringing factor depends on gap/thickness ratio
        gap = 0.02e-3  # Assume 20 µm inter-pixel gap
        C_inter = eps_0 * self.epsilon_r * perimeter * 0.5 * self.thickness / self.thickness
        
        # Total pixel capacitance
        C_total = C_bulk + C_inter
        
        return {
            'C_bulk': C_bulk,
            'C_inter': C_inter,
            'C_total': C_total,
            'C_bulk_fF': C_bulk * 1e15,
            'C_inter_fF': C_inter * 1e15,
            'C_total_fF': C_total * 1e15
        }
    
    def charge_per_photon(self, photon_energy_keV):
        """
        Calculate charge generated per photon.
        
        Q = E_photon / w × e
        """
        E_photon_eV = photon_energy_keV * 1e3
        n_pairs = E_photon_eV / self.pair_creation_energy
        Q = n_pairs * constants.e
        return {
            'n_pairs': n_pairs,
            'charge_C': Q,
            'charge_fC': Q * 1e15,
            'charge_electrons': n_pairs
        }
    
    def drift_time(self):
        """Calculate carrier drift times."""
        E = self.electric_field
        
        # Drift velocities
        v_e = self.mu_e * E
        v_h = self.mu_h * E
        
        # Drift times (worst case: full thickness)
        t_e = self.thickness / v_e
        t_h = self.thickness / v_h
        
        return {
            'v_electron_m_s': v_e,
            'v_hole_m_s': v_h,
            'v_electron_mm_ns': v_e * 1e-6,  # mm/ns
            'v_hole_mm_ns': v_h * 1e-6,
            't_electron_ns': t_e * 1e9,
            't_hole_ns': t_h * 1e9
        }
    
    def charge_collection_efficiency(self, interaction_depth_ratio):
        """
        Calculate CCE using Hecht equation.
        
        Parameters:
        -----------
        interaction_depth_ratio : float
            z/L where z is distance from cathode (0 to 1)
        """
        L = self.thickness
        E = self.electric_field
        z_ratio = interaction_depth_ratio
        
        # Hecht equation terms
        lambda_e = self.mu_tau_e * E  # Electron drift length
        lambda_h = self.mu_tau_h * E  # Hole drift length
        
        # CCE for electrons (drift toward anode)
        CCE_e = (lambda_e / L) * (1 - np.exp(-(1 - z_ratio) * L / lambda_e))
        
        # CCE for holes (drift toward cathode)
        CCE_h = (lambda_h / L) * (1 - np.exp(-z_ratio * L / lambda_h))
        
        CCE_total = CCE_e + CCE_h
        
        return {
            'CCE_electron': CCE_e,
            'CCE_hole': CCE_h,
            'CCE_total': CCE_total,
            'lambda_e_mm': lambda_e * 1e3,
            'lambda_h_mm': lambda_h * 1e3
        }


# =============================================================================
# ELECTRONICS PARAMETERS
# =============================================================================

class FrontEndElectronics:
    """Front-end electronics design parameters."""
    
    def __init__(self, detector):
        self.det = detector
        
    def required_parameters(self):
        """Calculate required electronics parameters."""
        
        flux_per_pixel = self.det.flux_per_pixel()
        time_between = self.det.time_between_events()
        
        # Dead time requirement
        # For <10% pile-up: dead_time < 0.1 × time_between_events
        # For <1% pile-up: dead_time < 0.01 × time_between_events
        dead_time_10pct = 0.1 * time_between
        dead_time_1pct = 0.01 * time_between
        
        # Shaping time (must be shorter than dead time)
        # Typically: shaping_time ≈ 0.3-0.5 × dead_time
        shaping_time_max = 0.5 * dead_time_10pct
        
        # Minimum bandwidth
        bandwidth_min = 1 / (2 * np.pi * shaping_time_max)
        
        return {
            'flux_per_pixel_Mcps': flux_per_pixel / 1e6,
            'time_between_events_ns': time_between * 1e9,
            'dead_time_10pct_pileup_ns': dead_time_10pct * 1e9,
            'dead_time_1pct_pileup_ns': dead_time_1pct * 1e9,
            'max_shaping_time_ns': shaping_time_max * 1e9,
            'min_bandwidth_MHz': bandwidth_min / 1e6
        }
    
    def noise_analysis(self, C_input_fF, photon_energy_keV=60):
        """
        Calculate ENC (Equivalent Noise Charge) and SNR.
        
        Noise sources:
        1. Thermal noise (series): ENC² ∝ C²/gm × 1/τ
        2. Shot noise (parallel): ENC² ∝ I_leak × τ  
        3. 1/f noise: ENC² ∝ C²
        """
        C_det = self.det.detector_capacitance()['C_total']
        C_total = C_det + C_input_fF * 1e-15  # Total input capacitance
        
        # Typical ASIC parameters
        gm = 1e-3           # Transconductance (S)
        I_leak = 1e-12      # Leakage current (A) - 1 pA typical for CdZnTe
        tau_shaping = 20e-9  # Shaping time (s)
        
        # Series (thermal) noise
        k_B = constants.k
        T = 300  # Temperature (K)
        ENC_series_squared = (4 * k_B * T / gm) * (C_total**2) / tau_shaping
        
        # Parallel (shot) noise
        ENC_parallel_squared = constants.e * I_leak * tau_shaping / 2
        
        # Total ENC
        ENC_total = np.sqrt(ENC_series_squared + ENC_parallel_squared)
        ENC_electrons = ENC_total / constants.e
        
        # Signal
        signal = self.det.charge_per_photon(photon_energy_keV)
        signal_electrons = signal['n_pairs']
        
        # SNR
        SNR = signal_electrons / ENC_electrons
        
        # Energy resolution (FWHM)
        # FWHM = 2.355 × σ = 2.355 × (w × ENC) / E_photon
        FWHM_keV = 2.355 * self.det.pair_creation_energy * ENC_electrons / 1000
        
        return {
            'C_detector_fF': C_det * 1e15,
            'C_input_fF': C_input_fF,
            'C_total_fF': C_total * 1e15,
            'ENC_electrons': ENC_electrons,
            'ENC_fC': ENC_total * 1e15,
            'signal_electrons': signal_electrons,
            'SNR': SNR,
            'SNR_dB': 20 * np.log10(SNR),
            'FWHM_keV': FWHM_keV
        }
    
    def pileup_analysis(self):
        """Analyze pile-up effects at given flux."""
        flux = self.det.flux_per_pixel()
        
        dead_times_ns = np.array([5, 10, 20, 50, 100, 200])
        
        results = []
        for dt in dead_times_ns:
            dt_s = dt * 1e-9
            
            # Non-paralyzable model: R_out = R_in / (1 + R_in × τ)
            R_out_nonparalyzable = flux / (1 + flux * dt_s)
            
            # Paralyzable model: R_out = R_in × exp(-R_in × τ)
            R_out_paralyzable = flux * np.exp(-flux * dt_s)
            
            # Count loss
            loss_nonparalyzable = (1 - R_out_nonparalyzable / flux) * 100
            loss_paralyzable = (1 - R_out_paralyzable / flux) * 100
            
            results.append({
                'dead_time_ns': dt,
                'output_rate_nonpar_Mcps': R_out_nonparalyzable / 1e6,
                'output_rate_par_Mcps': R_out_paralyzable / 1e6,
                'count_loss_nonpar_pct': loss_nonparalyzable,
                'count_loss_par_pct': loss_paralyzable
            })
        
        return results
    
    def recommended_specs(self):
        """Generate recommended electronics specifications."""
        
        cap = self.det.detector_capacitance()
        req = self.required_parameters()
        charge = self.det.charge_per_photon(60)  # 60 keV reference
        drift = self.det.drift_time()
        
        specs = {
            'topology': 'Charge Sensitive Amplifier (CSA) + Shaper + Discriminator',
            'architecture': 'Photon Counting with Pile-up Rejection',
            
            # Input stage
            'input_capacitance_fF': '< 50 fF (minimize for low noise)',
            'detector_capacitance_fF': f'{cap["C_total_fF"]:.1f}',
            'feedback_capacitance_fF': '5-10 fF',
            
            # Gain and dynamic range
            'CSA_gain_mV_fC': '50-100',
            'signal_60keV_fC': f'{charge["charge_fC"]:.2f}',
            'signal_60keV_electrons': f'{charge["n_pairs"]:.0f}',
            'dynamic_range_keV': '5-150',
            
            # Timing
            'peaking_time_ns': '< 20',
            'dead_time_ns': '< 10 (for <10% pileup at 27 Mcps)',
            'time_resolution_ns': '< 5',
            
            # Noise
            'target_ENC_electrons': '< 100 e⁻ rms',
            'target_threshold_keV': '< 5',
            
            # Count rate
            'max_count_rate_Mcps': '> 30 (per pixel)',
            
            # Power
            'power_per_pixel_uW': '< 100',
            'total_power_mW': f'< {self.det.n_pixels_total * 0.1:.0f}',
            
            # Charge collection
            'electron_drift_time_ns': f'{drift["t_electron_ns"]:.1f}',
            'hole_drift_time_ns': f'{drift["t_hole_ns"]:.1f}',
        }
        
        return specs


# =============================================================================
# MAIN ANALYSIS
# =============================================================================

def main():
    print("=" * 70)
    print("CdZnTe PIXEL DETECTOR ELECTRONICS DESIGN ANALYSIS")
    print("=" * 70)
    
    # Initialize detector
    det = CdZnTeDetector()
    elec = FrontEndElectronics(det)
    
    # Detector geometry
    print("\n" + "=" * 70)
    print("1. DETECTOR GEOMETRY")
    print("=" * 70)
    print(f"  Array size:           {det.n_pixels_x} × {det.n_pixels_y} = {det.n_pixels_total} pixels")
    print(f"  Pixel pitch:          {det.pixel_pitch*1e3:.2f} mm")
    print(f"  Pixel area:           {det.pixel_area()[1]:.4f} mm²")
    print(f"  Thickness:            {det.thickness*1e3:.1f} mm")
    print(f"  Total area:           {det.detector_area()[1]:.2f} mm²")
    print(f"  w/L ratio:            {det.pixel_width/det.thickness:.3f}")
    
    # Material properties
    print("\n" + "=" * 70)
    print("2. CdZnTe MATERIAL PROPERTIES")
    print("=" * 70)
    print(f"  Relative permittivity (εr): {det.epsilon_r}")
    print(f"  Bandgap:                    {det.bandgap} eV")
    print(f"  Pair creation energy (w):   {det.pair_creation_energy} eV")
    print(f"  Electron mobility (μe):     {det.mu_e*1e4:.0f} cm²/(V·s)")
    print(f"  Hole mobility (μh):         {det.mu_h*1e4:.0f} cm²/(V·s)")
    print(f"  Electron lifetime (τe):     {det.tau_e*1e6:.1f} µs")
    print(f"  Hole lifetime (τh):         {det.tau_h*1e6:.1f} µs")
    print(f"  μτ electron:                {det.mu_tau_e*1e4:.2e} cm²/V")
    print(f"  μτ hole:                    {det.mu_tau_h*1e4:.2e} cm²/V")
    
    # Operating conditions
    print("\n" + "=" * 70)
    print("3. OPERATING CONDITIONS")
    print("=" * 70)
    print(f"  Bias voltage:         {det.bias_voltage} V")
    print(f"  Electric field:       {det.electric_field/1e5:.1f} kV/cm")
    print(f"  Photon flux density:  {det.flux_density/1e6:.0f} Mcps/mm²")
    print(f"  Flux per pixel:       {det.flux_per_pixel()/1e6:.1f} Mcps")
    print(f"  Time between events:  {det.time_between_events()*1e9:.1f} ns")
    
    # Capacitance
    print("\n" + "=" * 70)
    print("4. DETECTOR CAPACITANCE")
    print("=" * 70)
    cap = det.detector_capacitance()
    print(f"  Bulk capacitance:     {cap['C_bulk_fF']:.2f} fF")
    print(f"  Inter-pixel cap:      {cap['C_inter_fF']:.2f} fF (estimated)")
    print(f"  Total pixel cap:      {cap['C_total_fF']:.2f} fF")
    print(f"  Note: Actual value depends on pixel layout - simulate with Elmer!")
    
    # Drift times
    print("\n" + "=" * 70)
    print("5. CARRIER DRIFT")
    print("=" * 70)
    drift = det.drift_time()
    print(f"  Electron velocity:    {drift['v_electron_mm_ns']:.3f} mm/ns")
    print(f"  Hole velocity:        {drift['v_hole_mm_ns']:.4f} mm/ns")
    print(f"  Electron drift time:  {drift['t_electron_ns']:.1f} ns (full thickness)")
    print(f"  Hole drift time:      {drift['t_hole_ns']:.0f} ns (full thickness)")
    
    # Signal
    print("\n" + "=" * 70)
    print("6. SIGNAL GENERATION")
    print("=" * 70)
    for E in [20, 40, 60, 80, 100, 140]:
        sig = det.charge_per_photon(E)
        print(f"  {E:3d} keV: {sig['n_pairs']:6.0f} e⁻  = {sig['charge_fC']:.2f} fC")
    
    # Electronics requirements
    print("\n" + "=" * 70)
    print("7. ELECTRONICS REQUIREMENTS (for 250 Mcps/mm²)")
    print("=" * 70)
    req = elec.required_parameters()
    print(f"  Flux per pixel:           {req['flux_per_pixel_Mcps']:.1f} Mcps")
    print(f"  Time between events:      {req['time_between_events_ns']:.1f} ns")
    print(f"  Dead time (<10% pileup):  < {req['dead_time_10pct_pileup_ns']:.1f} ns")
    print(f"  Dead time (<1% pileup):   < {req['dead_time_1pct_pileup_ns']:.2f} ns")
    print(f"  Max shaping time:         < {req['max_shaping_time_ns']:.1f} ns")
    print(f"  Min bandwidth:            > {req['min_bandwidth_MHz']:.0f} MHz")
    
    # Pile-up analysis
    print("\n" + "=" * 70)
    print("8. PILE-UP ANALYSIS (at 27.2 Mcps/pixel)")
    print("=" * 70)
    print(f"  {'Dead Time':>12} | {'Output (Mcps)':>14} | {'Count Loss':>12}")
    print(f"  {'(ns)':>12} | {'Non-par / Par':>14} | {'%':>12}")
    print("  " + "-" * 50)
    pileup = elec.pileup_analysis()
    for p in pileup:
        print(f"  {p['dead_time_ns']:>12} | {p['output_rate_nonpar_Mcps']:>6.1f} / {p['output_rate_par_Mcps']:>5.1f} | "
              f"{p['count_loss_nonpar_pct']:>5.1f} / {p['count_loss_par_pct']:>5.1f}")
    
    # Noise analysis
    print("\n" + "=" * 70)
    print("9. NOISE ANALYSIS (60 keV photon)")
    print("=" * 70)
    for C_in in [10, 20, 50, 100, 200]:
        noise = elec.noise_analysis(C_in, 60)
        print(f"  C_input={C_in:3d} fF: ENC={noise['ENC_electrons']:5.0f} e⁻, "
              f"SNR={noise['SNR']:.0f}, FWHM={noise['FWHM_keV']:.2f} keV")
    
    # Recommended specifications
    print("\n" + "=" * 70)
    print("10. RECOMMENDED ELECTRONICS SPECIFICATIONS")
    print("=" * 70)
    specs = elec.recommended_specs()
    for key, value in specs.items():
        print(f"  {key.replace('_', ' ').title():.<40} {value}")
    
    # CCE plot
    print("\n" + "=" * 70)
    print("11. GENERATING PLOTS...")
    print("=" * 70)
    
    # Create figure
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    
    # Plot 1: Charge Collection Efficiency
    ax1 = axes[0, 0]
    z_ratio = np.linspace(0, 1, 100)
    CCE = [det.charge_collection_efficiency(z) for z in z_ratio]
    CCE_e = [c['CCE_electron'] for c in CCE]
    CCE_h = [c['CCE_hole'] for c in CCE]
    CCE_t = [c['CCE_total'] for c in CCE]
    ax1.plot(z_ratio, CCE_e, 'b-', label='Electrons', linewidth=2)
    ax1.plot(z_ratio, CCE_h, 'r-', label='Holes', linewidth=2)
    ax1.plot(z_ratio, CCE_t, 'k-', label='Total', linewidth=2)
    ax1.set_xlabel('Normalized Depth (z/L)', fontsize=11)
    ax1.set_ylabel('Charge Collection Efficiency', fontsize=11)
    ax1.set_title('CCE vs Interaction Depth', fontsize=12)
    ax1.legend()
    ax1.grid(True, alpha=0.3)
    ax1.set_xlim([0, 1])
    ax1.set_ylim([0, 1.1])
    
    # Plot 2: Pile-up vs Dead Time
    ax2 = axes[0, 1]
    dt_range = np.linspace(1, 100, 100)
    flux = det.flux_per_pixel()
    loss_nonpar = [(1 - flux/(1 + flux*dt*1e-9)/flux)*100 for dt in dt_range]
    loss_par = [(1 - np.exp(-flux*dt*1e-9))*100 for dt in dt_range]
    ax2.plot(dt_range, loss_nonpar, 'b-', label='Non-paralyzable', linewidth=2)
    ax2.plot(dt_range, loss_par, 'r-', label='Paralyzable', linewidth=2)
    ax2.axhline(y=10, color='gray', linestyle='--', label='10% loss')
    ax2.axhline(y=1, color='gray', linestyle=':', label='1% loss')
    ax2.set_xlabel('Dead Time (ns)', fontsize=11)
    ax2.set_ylabel('Count Loss (%)', fontsize=11)
    ax2.set_title(f'Pile-up Loss at {flux/1e6:.1f} Mcps/pixel', fontsize=12)
    ax2.legend()
    ax2.grid(True, alpha=0.3)
    ax2.set_xlim([0, 100])
    ax2.set_ylim([0, 100])
    
    # Plot 3: ENC vs Input Capacitance
    ax3 = axes[1, 0]
    C_range = np.linspace(5, 200, 50)
    ENC_values = [elec.noise_analysis(C, 60)['ENC_electrons'] for C in C_range]
    ax3.plot(C_range, ENC_values, 'b-', linewidth=2)
    ax3.axhline(y=100, color='r', linestyle='--', label='Target: 100 e⁻')
    ax3.set_xlabel('Input Capacitance (fF)', fontsize=11)
    ax3.set_ylabel('ENC (electrons rms)', fontsize=11)
    ax3.set_title('Equivalent Noise Charge', fontsize=12)
    ax3.legend()
    ax3.grid(True, alpha=0.3)
    
    # Plot 4: Signal vs Photon Energy
    ax4 = axes[1, 1]
    E_range = np.linspace(5, 150, 50)
    signal_fC = [det.charge_per_photon(E)['charge_fC'] for E in E_range]
    ax4.plot(E_range, signal_fC, 'b-', linewidth=2)
    ax4.set_xlabel('Photon Energy (keV)', fontsize=11)
    ax4.set_ylabel('Signal Charge (fC)', fontsize=11)
    ax4.set_title('Signal vs Photon Energy', fontsize=12)
    ax4.grid(True, alpha=0.3)
    
    # Add reference lines
    for E, name in [(20, '20 keV'), (60, '60 keV'), (140, '140 keV')]:
        sig = det.charge_per_photon(E)['charge_fC']
        ax4.axvline(x=E, color='gray', linestyle=':', alpha=0.5)
        ax4.annotate(f'{name}\n{sig:.2f} fC', xy=(E, sig), xytext=(E+10, sig),
                    fontsize=9, ha='left')
    
    plt.tight_layout()
    plt.savefig('electronics_design_analysis.png', dpi=200)
    print("  Saved: electronics_design_analysis.png")
    plt.show()
    
    print("\n" + "=" * 70)
    print("ANALYSIS COMPLETE")
    print("=" * 70)


if __name__ == "__main__":
    main()
