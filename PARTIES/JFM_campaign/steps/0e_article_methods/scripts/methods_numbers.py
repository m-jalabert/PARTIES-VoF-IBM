#!/usr/bin/env python3
"""Sub-step 0e: the Methods numbers ledger (setup.*, nondim.*, numerics.*, valid.*).

Every value is read by script, never typed:
- the R0 decks (parties.inp, p_mobile.inp) and case.json, through jfm_lib.io.Run
  (reduced provenance of R0_n24 / R0_n32 / R0_n24_ctrl);
- the module constants of P1b `prepare.py` (parsed with ast, not imported);
- the dev6/dev7 result files of the P1b record.

Precedence (declared in the 0e plan): physical inputs and scalings from
case.json, every numerical setting from the deck. Disagreements are written to
results/c3_consistency.json together with the C3 recomputation of every derived
group from the dimensional inputs.

    python scripts/methods_numbers.py
"""
import ast
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
CAMP = HERE.parents[1]
sys.path.insert(0, str(CAMP / 'tools'))
from jfm_lib.io import Run            # noqa: E402
from jfm_lib.ledger import Ledger     # noqa: E402

P1B = CAMP.parent / 'testcases' / 'ECCO_TESTS' / 'StageB3_scenarios' / 'P1b_shelf'
PREPARE = P1B / 'scripts' / 'prepare.py'
DEV6 = P1B / 'results' / 'dev6_20261028' / 'dev6_full.json'
DEV7 = P1B / 'results' / 'dev7_20261030' / 'dev7_full.json'
SRC_DECK = 'deck parties.inp of {} (reduced provenance, jfm_lib.io.Run)'
SRC_CASE = 'case.json of R0_n24 (reduced provenance), section {}'
SRC_PREP = 'P1b scripts/prepare.py module constant {}'
SRC_DEV6 = 'P1b results/dev6_20261028/dev6_full.json: {}'
SRC_DEV7 = 'P1b results/dev7_20261030/dev7_full.json: {}'
SCRIPT = 'scripts/methods_numbers.py'


def prepare_constants():
    """Module-level numeric constants of prepare.py, without executing it."""
    out = {}
    for node in ast.parse(PREPARE.read_text()).body:
        if isinstance(node, ast.Assign):
            try:
                val = ast.literal_eval(node.value)
            except ValueError:
                continue
            for tgt in node.targets:
                if isinstance(tgt, ast.Name):
                    out[tgt.id] = val
                elif isinstance(tgt, ast.Tuple) and isinstance(val, tuple):
                    for t, v in zip(tgt.elts, val):
                        out[t.id] = v
    # the setup heat capacity is a literal inside three_equation()
    src = ast.get_source_segment(PREPARE.read_text(), next(
        n for n in ast.parse(PREPARE.read_text()).body
        if isinstance(n, ast.FunctionDef) and n.name == 'three_equation'))
    lits = [n.value for n in ast.walk(ast.parse(src)) if isinstance(n, ast.Constant)
            and isinstance(n.value, float) and n.value > 1000]
    assert lits == [3974.0], lits
    out['CP_SETUP'] = lits[0]
    return out


def vec(s):
    return [float(x) for x in s.strip('{} ').split(',')]


def main():
    L = Ledger('0e')
    L.data = {}
    r24, r32, ctrl = Run('R0_n24'), Run('R0_n32'), Run('R0_n24_ctrl')
    d24, d32 = r24.deck, r32.deck
    cj = r24.case_json
    ph, te, sc, eos, liq, ini, geo = (cj[k] for k in (
        'physical', 'three_equation', 'scaling', 'eos', 'liquidus', 'initial_state', 'geometry'))
    pc = prepare_constants()
    report = dict(case_json_vs_deck=[], recomputed=[], shared_deck_keys_equal=None)

    def add(key, value, unit, definition, source):
        L.add(key, value, unit=unit, definition=definition, source=f'{source}; {SCRIPT}')

    # ------------------------------------------------------------ setup.*
    S = 'setup.'
    add(S + 'pressure', ph['p_dbar'], 'dbar', 'sea pressure of the fixed-pressure EOS and liquidus', SRC_CASE.format('physical'))
    add(S + 'T_M', ph['CT_mixed_layer_C'], 'degC', 'mixed-layer Conservative Temperature', SRC_CASE.format('physical'))
    add(S + 'S_M', ph['SA_mixed_layer_g_kg'], 'g/kg', 'mixed-layer Absolute Salinity; salinity scale', SRC_CASE.format('physical'))
    add(S + 'ustar', ph['ustar_m_s'] * 100, 'cm/s', 'friction velocity of the three-equation set-up (no shear is imposed in the DNS)', SRC_CASE.format('physical'))
    add(S + 'Gamma_T', ph['Gamma_T'], '', 'heat transfer coefficient (Jenkins et al. 2010)', SRC_CASE.format('physical'))
    add(S + 'Gamma_S', ph['Gamma_S'], '', 'salt transfer coefficient (Jenkins et al. 2010)', SRC_CASE.format('physical'))
    add(S + 'T_ice_interior', ph['T_ice_interior_C'], 'degC', 'ice interior temperature, used only in the set-up heat balance', SRC_CASE.format('physical'))
    add(S + 'rho_i', pc['RHO_I'], 'kg/m^3', 'ice density in the set-up balance', SRC_PREP.format('RHO_I'))
    add(S + 'c_i', pc['C_I'], 'J/(kg K)', 'ice heat capacity in the set-up balance', SRC_PREP.format('C_I'))
    add(S + 'cp_setup', pc['CP_SETUP'], 'J/(kg K)', 'water heat capacity in the set-up heat balance (literal in three_equation())', SRC_PREP.format('three_equation literal'))
    add(S + 'd', ph['d_m'] * 1e3, 'mm', 'grain diameter; length scale', SRC_CASE.format('physical'))
    add(S + 'rho_p', ph['rho_p_kg_m3'], 'kg/m^3', 'grain (quartz) density', SRC_CASE.format('physical'))
    add(S + 'rho0', ph['rho0_kg_m3'], 'kg/m^3', 'reference water density (mixed layer at 700 dbar)', SRC_CASE.format('physical'))
    add(S + 'nu', ph['nu_m2_s'], 'm^2/s', 'kinematic viscosity', SRC_CASE.format('physical'))
    add(S + 'kappa_T', ph['kappa_T_m2_s'], 'm^2/s', 'thermal diffusivity', SRC_CASE.format('physical'))
    add(S + 'D_S_phys', ph['salt_diffusivity_physical_m2_s'], 'm^2/s', 'physical salt diffusivity (sets delta_S)', SRC_CASE.format('physical'))
    add(S + 'cp', ph['cp_J_kg_K'], 'J/(kg K)', 'heat capacity in the Stefan number (TEOS-10 cp0)', SRC_CASE.format('physical'))
    add(S + 'latent', ph['latent_J_kg'] / 1e3, 'kJ/kg', 'latent heat of fusion', SRC_CASE.format('physical'))
    add(S + 'g', pc['G'], 'm/s^2', 'gravitational acceleration', SRC_PREP.format('G'))
    add(S + 'S_b', te['SA_interface_g_kg'], 'g/kg', 'interface salinity of the three-equation state', SRC_CASE.format('three_equation'))
    add(S + 'T_b', te['CT_interface_C'], 'degC', 'interface temperature (freezing point at S_b, 700 dbar)', SRC_CASE.format('three_equation'))
    add(S + 'meltwater_fraction_b', te['meltwater_fraction_interface'], '', '1 - S_b/S_M', SRC_CASE.format('three_equation'))
    add(S + 'melt_rate_3eq', te['melt_rate_m_yr'], 'm/yr', 'three-equation melt rate (set-up only, not imposed)', SRC_CASE.format('three_equation'))
    add(S + 'delta_T', te['delta_T_m'] * 1e3, 'mm', 'kappa_T/(u* Gamma_T)', SRC_CASE.format('three_equation'))
    add(S + 'delta_S', te['delta_S_m'] * 1e3, 'mm', 'D_S/(u* Gamma_S)', SRC_CASE.format('three_equation'))
    add(S + 'delta_T_d', te['delta_T_d'], 'd', 'delta_T in grain diameters', SRC_CASE.format('three_equation'))
    add(S + 'delta_S_d', te['delta_S_d'], 'd', 'delta_S in grain diameters', SRC_CASE.format('three_equation'))
    add(S + 'ell_T', float(d24['sublayer_ell_T']), 'd', 'erf length of the initial theta profile, 2 delta_T/sqrt(pi)', SRC_DECK.format('R0_n24'))
    add(S + 'ell_S', float(d24['sublayer_ell_S']), 'd', 'erf length of the initial s and c profiles, 2 delta_S/sqrt(pi)', SRC_DECK.format('R0_n24'))
    add(S + 's_i', float(d24['sublayer_s_interface']), '', 'interface salinity S_b/S_M', SRC_DECK.format('R0_n24'))
    # box and grain
    Lx, Ly, Lz = (float(d24[a + 'max']) - float(d24[a + 'min']) for a in 'xyz')
    add(S + 'box.Lx', Lx, 'd', 'box length in x (periodic)', SRC_DECK.format('R0_n24'))
    add(S + 'box.Ly', Ly, 'd', 'box height (y, vertical; ice on top)', SRC_DECK.format('R0_n24'))
    add(S + 'box.Lz', Lz, 'd', 'box length in z (periodic)', SRC_DECK.format('R0_n24'))
    y_int = r24.y_interface
    add(S + 'y_interface', y_int, 'd', 'initial ice-water interface height', SRC_DECK.format('R0_n24') + ' (vof_slab_x0)')
    add(S + 'ice_thickness', float(d24['ymax']) - y_int, 'd', 'initial ice block thickness', SRC_DECK.format('R0_n24'))
    pm = r24.path('p_mobile.inp').read_text().split()
    xg, yg, zg, rg = (float(v) for v in pm[1:5])
    add(S + 'grain.y0', yg, 'd', 'initial grain-centre height', 'p_mobile.inp of R0_n24')
    add(S + 'grain.gap', y_int - (yg + rg), 'd', 'initial gap between grain top and ice interface', 'p_mobile.inp + deck of R0_n24')
    add(S + 'grain.depth0', y_int - yg, 'd', 'initial grain-centre depth below the interface', 'p_mobile.inp + deck of R0_n24')
    add(S + 'debris_fraction', geo['lateral_period_debris_volume_fraction'] * 100, '%',
        'grain volume over an 8 x 8 x 1 d debris sheet: (pi/6)/(Lx Lz)', SRC_CASE.format('geometry'))
    add(S + 'ctrl.cells_xz', int(ctrl.deck['NXM']), '', 'horizontal cells of the strip control in x and z', SRC_DECK.format('R0_n24_ctrl'))

    # ------------------------------------------------------------ nondim.*
    N = 'nondim.'
    add(N + 'U_ref', sc['U_ref_m_s'] * 1e3, 'mm/s', 'velocity scale sqrt(g beta S_M d)', SRC_CASE.format('scaling'))
    add(N + 't_ref', sc['t_ref_s'] * 1e3, 'ms', 'time scale d/U_ref', SRC_CASE.format('scaling'))
    add(N + 'beta_S', sc['beta_per_g_kg'], 'kg/g', 'haline contraction coefficient of the fitted EOS', SRC_CASE.format('scaling'))
    add(N + 'DeltaT', sc['DeltaT_K'], 'K', 'temperature scale T_M - T_b', SRC_CASE.format('scaling'))
    add(N + 'Re', float(d24['Re']), '', 'U_ref d/nu', SRC_DECK.format('R0_n24'))
    add(N + 'Pr', sc['Pr'], '', 'nu/kappa_T', SRC_CASE.format('scaling'))
    add(N + 'Sc', ph['Sc_sim'], '', 'simulated Schmidt number nu/D_S,sim', SRC_CASE.format('physical'))
    pe = vec(d24['Pe'])
    add(N + 'Pe_T', pe[0], '', 'U_ref d/kappa_T', SRC_DECK.format('R0_n24') + ' Pe[0]')
    add(N + 'Pe_S', pe[1], '', 'U_ref d/D_S,sim (= Re Sc)', SRC_DECK.format('R0_n24') + ' Pe[1]')
    add(N + 'Pe_c', pe[2], '', 'meltwater-tracer Peclet number (= Pe_S)', SRC_DECK.format('R0_n24') + ' Pe[2]')
    add(N + 'Le', sc['Le'], '', 'Lewis number kappa_T/D_S,sim', SRC_CASE.format('scaling'))
    add(N + 'St', float(d24['stefan']), '', 'Stefan number c_p DeltaT / L', SRC_DECK.format('R0_n24'))
    add(N + 'G_star', -vec(d24['grav'])[1], '', 'nondimensional gravity g d/U_ref^2 (particle equations)', SRC_DECK.format('R0_n24') + ' grav')
    add(N + 'rho_ratio', float(d24['rho_s']), '', 'rho_p/rho0', SRC_DECK.format('R0_n24'))
    add(N + 'Ga', sc['Ga'], '', 'Galileo number sqrt((rho_p/rho0 - 1) g d^3)/nu', SRC_CASE.format('scaling'))
    add(N + 'Re_p_SN', sc['Re_p_SchillerNaumann'], '', 'Re_p from Schiller-Naumann, Re(1 + 0.15 Re^0.687) = Ga^2/18', SRC_CASE.format('scaling'))
    add(N + 'w_SN', sc['w_s_m_s'] * 1e3, 'mm/s', 'Schiller-Naumann settling speed (scale estimate only)', SRC_CASE.format('scaling'))
    add(N + 'w_SN_over_U', sc['w_s_over_Uref'], '', 'w_SN/U_ref', SRC_CASE.format('scaling'))
    add(N + 'Fr_layer', sc['Froude_ws_over_Nd'], '', 'w_SN/(N_max d) at the steepest initial gradient', SRC_CASE.format('scaling'))
    # EOS and liquidus
    add(N + 'eos.q', float(d24['eos_q']), '', 'EOS exponent', SRC_DECK.format('R0_n24'))
    add(N + 'eos.betaT', float(d24['eos_betaT']), '', 'thermal EOS coefficient', SRC_DECK.format('R0_n24'))
    add(N + 'eos.betaS', float(d24['eos_betaS']), '', 'haline EOS coefficient', SRC_DECK.format('R0_n24'))
    add(N + 'eos.Tmd0', float(d24['eos_Tmd0']), '', 'density-maximum temperature at s = 0', SRC_DECK.format('R0_n24'))
    add(N + 'eos.Tmd_slope', float(d24['eos_Tmd_slope']), '', 'slope of the density-maximum locus in s', SRC_DECK.format('R0_n24'))
    add(N + 'eos.rho_err_max', eos['density_error_kg_m3']['max_absolute'], 'kg/m^3', 'max density error of the EOS fit over liquid states (SA 10-36 g/kg, CT -2.2 to 0.4 degC)', SRC_CASE.format('eos'))
    add(N + 'eos.drho_dT_err_max', eos['thermal_derivative_error_kg_m3_K']['max_absolute'], 'kg/(m^3 K)', 'max error of d rho/d CT of the EOS fit', SRC_CASE.format('eos'))
    add(N + 'eos.SA_min', eos['SA_range_g_kg'][0], 'g/kg', 'EOS fit range, lower salinity', SRC_CASE.format('eos'))
    add(N + 'eos.SA_max', eos['SA_range_g_kg'][1], 'g/kg', 'EOS fit range, upper salinity', SRC_CASE.format('eos'))
    add(N + 'eos.CT_min', eos['CT_range_C'][0], 'degC', 'EOS fit range, lower temperature', SRC_CASE.format('eos'))
    add(N + 'eos.CT_max', eos['CT_range_C'][1], 'degC', 'EOS fit range, upper temperature', SRC_CASE.format('eos'))
    add(N + 'liq.T_melt', float(d24['T_melt']), '', 'liquidus intercept theta_L(0)', SRC_DECK.format('R0_n24'))
    add(N + 'liq.slope', float(d24['liquidus_slope']), '', 'liquidus slope Lambda in theta_L = T_melt - Lambda s', SRC_DECK.format('R0_n24'))
    add(N + 'liq.err_max', liq['error_over_SA_10_35_K']['max_absolute'], 'K', 'max error of the linear liquidus over SA 10-35 g/kg', SRC_CASE.format('liquidus'))
    add(N + 'rho_jump_layer', -ini['rho_minus_rho_M_kg_m3'][0], 'kg/m^3', 'density deficit of interface water relative to the mixed layer', SRC_CASE.format('initial_state'))
    add(N + 'rho_jump_over_excess', -ini['rho_minus_rho_M_kg_m3'][0] / (ph['rho_p_kg_m3'] - ph['rho0_kg_m3']) * 100, '%',
        'layer density jump over the grain excess density', SRC_CASE.format('initial_state + physical'))

    # ------------------------------------------------------------ numerics.*
    M = 'numerics.'
    for tag, d in (('n24', d24), ('n32', d32)):
        src = SRC_DECK.format('R0_' + tag)
        nx = int(d['NXM'])
        add(M + f'cells_per_d.{tag}', nx / Lx, '', 'grid cells per grain diameter', src)
        add(M + f'NX.{tag}', nx, '', 'cells in x', src)
        add(M + f'NY.{tag}', int(d['NYM']), '', 'cells in y', src)
        add(M + f'NZ.{tag}', int(d['NZM']), '', 'cells in z', src)
        add(M + f'Mcells.{tag}', nx * int(d['NYM']) * int(d['NZM']) / 1e6, 'M', 'total cells, millions', src)
        add(M + f'Cn.{tag}', float(d['Cn']), 'd', 'Cahn number (interface half-width)', src)
        add(M + f'Cn_cells.{tag}', float(d['Cn']) * nx / Lx, 'cells', 'Cahn number in cells', src)
        add(M + f'Pe_CH.{tag}', float(d['Pe_CH']), '', 'Cahn-Hilliard Peclet number', src)
        add(M + f'melt_band_eps.{tag}', float(d['melt_band_eps']), '', 'melt-law band parameter epsilon', src)
        add(M + f'max_dt.{tag}', float(d['max_dt']), '', 'maximum time step (t_ref units)', src)
        add(M + f'default_dt.{tag}', float(d['default_dt']), '', 'initial time step', src)
    shared = ['cfl', 'darcy_tau', 'time_max', 'output_time_interval', 'Re', 'Pe', 'stefan', 'T_melt', 'liquidus_slope',
              'eos_q', 'eos_betaT', 'eos_betaS', 'eos_Tmd0', 'eos_Tmd_slope', 'rho_s', 'grav', 'sublayer_ell_T',
              'sublayer_ell_S', 'sublayer_s_interface', 'yang_salt_transport', 'sediment_cut_cell', 'ice_phase_advection',
              'CG_ETOL', 'P_CG_ETOL', 'ch_tol', 'conc_init_type', 'kappa_ice_ratio', 'conductivity_s', 'vol_heat_cap_s']
    report['shared_deck_keys_equal'] = {k: d24[k] == d32[k] for k in shared}
    src = SRC_DECK.format('R0_n24 and R0_n32 (equal)')
    add(M + 'cfl', float(d24['cfl']), '', 'CFL number of the adaptive time step', src)
    add(M + 'darcy_tau', float(d24['darcy_tau']), '', 'Darcy penalisation time of the ice', src)
    add(M + 't_end_run', float(d24['time_max']), '', 'end time of the R0 runs (t_ref units)', src)
    add(M + 'output_interval', float(d24['output_time_interval']), '', '3-D output interval (t_ref units)', src)
    add(M + 'cg_tol', float(d24['CG_ETOL']), '', 'relative tolerance of the momentum and scalar CG solves', src)
    add(M + 'p_cg_tol', float(d24['P_CG_ETOL']), '', 'relative tolerance of the pressure solve', src)
    add(M + 'ch_tol', float(d24['ch_tol']), '', 'tolerance of the Cahn-Hilliard solve', src)
    add(M + 'release_ramp_steps', int(d24['release_ramp_steps']), '', 'time steps of the release ramp', src)
    # compile-time constants of the frozen build (verified in results/traceability.md)
    BSRC = 'build_jfm_v6 src/Eulerian/SedimentCutCellFields.c #define {}'
    add(M + 'scc.theta_merge', 0.5, '', 'cut cells with fluid fraction below this are merged', BSRC.format('SCC_THETA_MERGE'))
    add(M + 'scc.proj_pad', 4.0, 'cells', 'thickness of the transport-velocity projection shell outside R', BSRC.format('SCC_PROJ_PAD'))
    add(M + 'scc.proj_tol', 1.0e-10, '', 'relative residual of the projection solve', BSRC.format('SCC_PROJ_TOL'))
    add(M + 'scc.nsub', 16, '', 'path sub-intervals of the swept-blocking integral', BSRC.format('SCC_NSUB'))
    add(M + 'scc.gauss', 8, '', 'Gauss points per sub-interval', 'build_jfm_v6 src/Eulerian/SedimentCutCell.c GL8_X[8]')
    add(M + 'scc.capacity_floor', 1.0e-10, '', 'capacity floor of closed-cell diagonals', 'build_jfm_v6 src/Eulerian/Include/SedimentCutCellFields.h #define SCC_THETA_FLOOR')
    add(M + 'yang_delta', 1.0e-6, '', 'regularisation delta of the Yang capacity W = f + delta', 'build_jfm_v6 src/IO/Input.c default yang_salt_delta')
    add(M + 'darcy_threshold', 0.9, '', 'ice fraction above which a face is penalised', 'build_jfm_v6 src/Eulerian/Include/VOF_DIFFUSE.h #define DIFFUSE_ICE_PENAL_THRESHOLD_VAL')
    report['cost'] = None

    # ------------------------------------------------------------ valid.* (App. A)
    j6, j7 = json.loads(DEV6.read_text()), json.loads(DEV7.read_text())
    V6, V7 = 'valid.dev6.', 'valid.dev7.'
    add(V6 + 'regressions', sum(j6['verdict']['R_bit_identical'].values()), '', 'bit-identical regressions (keys off)', SRC_DEV6.format('verdict.R_bit_identical'))
    add(V7 + 'regressions', sum(j7['verdict']['R_bit_identical'].values()), '', 'bit-identical regressions (build_v6)', SRC_DEV7.format('verdict.R_bit_identical'))
    add(V6 + 'passive_arms', sum(j6['verdict']['P_passive'].values()), '', 'arms whose non-tracer fields and grain path are bit-identical (tracer passive)', SRC_DEV6.format('verdict.P_passive'))
    add(V6 + 'uniform_max_dev', j6['consistency']['U24']['max_dev'], '', 'max |c - 1| of an initially uniform tracer over cells with alpha >= 0.5, t <= 2 (U24)', SRC_DEV6.format('consistency.U24.max_dev'))
    add(V6 + 'uniform_content_drift', j6['consistency']['U24']['content_rel_drift'], '', 'relative drift of sum alpha c of the uniform tracer', SRC_DEV6.format('consistency.U24.content_rel_drift'))
    for n in ('C24', 'C32'):
        t = n[1:]
        add(V6 + f'closed_tracer_max.n{t}', j6['retention'][n]['closed_content_max_gv'], 'V_g', 'max tracer held by closed cells (alpha <= 1e-9), t <= 2', SRC_DEV6.format(f'retention.{n}.closed_content_max_gv'))
        add(V6 + f'excess_below_2d.n{t}', j6['transport'][n]['excess_below_2d_gv'], 'V_g', 'excess meltwater below 2 d at t = 2, cut cells', SRC_DEV6.format(f'transport.{n}.excess_below_2d_gv'))
    for n, t in (('A4_24_v4', '24'), ('M32_A4_v4', '32')):
        add(V6 + f'v4_excess_below_2d.n{t}', j6['transport'][n]['excess_below_2d_gv'], 'V_g', 'excess meltwater below 2 d at t = 2, build_v4 support', SRC_DEV6.format(f'transport.{n}.excess_below_2d_gv'))
        add(V6 + f'v4_support_content.n{t}', j6['retention'][n]['support_content_gv'], 'V_g', 'tracer held in the grain support by build_v4 at t = 2', SRC_DEV6.format(f'retention.{n}.support_content_gv'))
    add(V6 + 'transport_diff_pct', 100 * j6['verdict']['T_transport']['cut_rel_diff'], '%', '|M32 - M24|/M24, excess below 2 d at t = 2, cut cells', SRC_DEV6.format('verdict.T_transport.cut_rel_diff'))
    add(V6 + 'v4_transport_diff_pct', 100 * j6['verdict']['T_transport']['v4_rel_diff'], '%', 'the same for build_v4', SRC_DEV6.format('verdict.T_transport.v4_rel_diff'))
    add(V6 + 'proj_tol_max', max(j6['health'][n]['proj_max_rel'] for n in ('C24', 'C32', 'U24')), '', 'largest final relative residual of the projection solves', SRC_DEV6.format('health.*.proj_max_rel'))
    add(V6 + 'cg_max_it', max(j6['health'][n]['cg_max_iterations'] for n in ('C24', 'C32', 'U24')), '', 'largest tracer PCG iteration count', SRC_DEV6.format('health.*.cg_max_iterations'))
    add(V7 + 'S_plus_c_max', j7['equivalence']['NT24']['max'], '', 'max |S + c - 1| in the no-ice twin over cells with alpha >= 0.5, t <= 2', SRC_DEV7.format('equivalence.NT24.max'))
    for n in ('CS24', 'CS32'):
        t = n[2:]
        add(V7 + f'closed_salt_max.n{t}', j7['salt_closed'][n]['max_gv'], 'V_g', 'max salt held by closed cells, normalised by the far-field salinity', SRC_DEV7.format(f'salt_closed.{n}.max_gv'))
        add(V7 + f'salt_drift.n{t}', j7['reported'][n]['salt_inventory_rel_drift'], '', 'relative drift of sum alpha W s at t = 2 (band term)', SRC_DEV7.format(f'reported.{n}.salt_inventory_rel_drift'))
    add(V7 + 'salt_drift.twin', j7['reported']['NT24']['salt_inventory_rel_drift'], '', 'relative salt-inventory drift in the no-ice twin', SRC_DEV7.format('reported.NT24.salt_inventory_rel_drift'))
    dy = abs(j7['reported']['CS24']['y_end'] - j7['reported']['dev6_C24']['y_end'])
    add(V7 + 'settling_change', dy, 'd', 'grain position change at t = 2 from cut-cell salt (CS24 vs dev6 C24)', SRC_DEV7.format('reported.CS24/dev6_C24.y_end'))
    add(V7 + 'salt_24_32_pct.cut', 100 * j7['reported']['salt_below_2d_24_32']['cut'], '%', '24/32 relative difference of the salt change below 2 d, cut cells', SRC_DEV7.format('reported.salt_below_2d_24_32.cut'))
    add(V7 + 'salt_24_32_pct.v4', 100 * j7['reported']['salt_below_2d_24_32']['v4'], '%', 'the same for the sealed build_v4 salt', SRC_DEV7.format('reported.salt_below_2d_24_32.v4'))
    # App. A depth plane and the dev criteria, parsed from the declared plan text in the JSON
    import re
    depth = float(re.search(r'excess_below_(\d+)d_gv', json.dumps(j6['transport'])).group(1))
    add('valid.depth', depth, 'd', 'depth of the plane below which App. A counts the excess meltwater', SRC_DEV6.format('transport.*.excess_below_<D>d_gv'))
    crit = {'valid.crit.uniform': (j6, 'U_consistency', r'max \|c - 1\| <= ([0-9.e-]+)'),
            'valid.crit.twin': (j7, 'E_equivalence', r'max \|S \+ c - 1\| <= ([0-9.e-]+)'),
            'valid.crit.closed_tracer': (j6, 'K_retention', r'<= ([0-9.e-]+) grain volumes'),
            'valid.crit.closed_salt': (j7, 'K_salt_closed', r'<= ([0-9.e-]+) grain volumes'),
            'valid.crit.alpha_min': (j6, 'U_consistency', r'theta >= ([0-9.]+)'),
            'valid.crit.alpha_closed': (j6, 'K_retention', r'theta <= ([0-9.e-]+)')}
    for k, (j, c, rx) in crit.items():
        txt = j['plan']['criteria'][c]
        add(k, float(re.search(rx, txt).group(1)), '', f'declared threshold: {txt[:150]}',
            (SRC_DEV6 if j is j6 else SRC_DEV7).format(f'plan.criteria.{c}'))
    from jfm_lib.pairing import D_END
    from jfm_lib.d8_exchange import R_SHELL
    add('setup.end_depth', D_END, 'd', 'campaign end state D16: grain centre this far below the interface', 'tools/jfm_lib/pairing.py D_END')
    add('setup.end_height_above_bottom', y_int - D_END - rg, 'd', 'gap between the grain bottom and the bottom wall at D16', 'deck + p_mobile.inp of R0_n24; pairing.D_END')
    add('setup.shell_radius', R_SHELL, 'd', 'radius of the D8 exchange shell', 'tools/jfm_lib/d8_exchange.py R_SHELL')
    # mini box of the dev tests, from the rescued deck of dev6b C24 (and C32 for the 32/d grid)
    from jfm_lib.io import parse_deck
    mb = parse_deck(HERE / 'figdata' / 'sources' / 'dev6b_21782734_C24' / 'parties.inp')
    mb32 = parse_deck(HERE / 'figdata' / 'sources' / 'dev6a_21782733_C32' / 'parties.inp')
    msrc = 'figdata/sources/dev6b_21782734_C24/parties.inp (rescued deck)'
    mLx, mLy, mLz = (float(mb[a + 'max']) - float(mb[a + 'min']) for a in 'xyz')
    add('valid.box.Lx', mLx, 'd', 'mini-box length in x and z (periodic)', msrc)
    add('valid.box.Ly', mLy, 'd', 'mini-box height', msrc)
    assert mLz == mLx
    add('valid.box.ice', mLy - float(mb['vof_slab_x0']) * mLy, 'd', 'mini-box ice thickness', msrc)
    add('valid.box.t_end', float(mb['time_max']), '', 'end time of the dev tests', msrc)
    add('valid.box.cells_per_d.n24', int(mb['NXM']) / mLx, '', 'mini-box cells per d (24/d arms)', msrc)
    add('valid.box.cells_per_d.n32', int(mb32['NXM']) / mLx, '', 'mini-box cells per d (32/d arms)', msrc.replace('dev6b_21782734_C24', 'dev6a_21782733_C32'))
    pmb = (HERE / 'figdata' / 'sources' / 'dev6b_21782734_C24' / 'p_mobile.inp').read_text().split()
    add('valid.box.gap', float(mb['vof_slab_x0']) * mLy - float(pmb[2]) - float(pmb[4]), 'd', 'initial gap between grain top and ice', msrc + ' + p_mobile.inp')
    for k in ('Cn', 'max_dt', 'Re', 'Pe', 'stefan', 'darcy_tau'):
        assert mb[k] == d24[k], (k, mb[k], d24[k])   # same physics and band as R0 at 24/d

    # ------------------------------------------------------------ C3 recomputation
    rho0, g, d = ph['rho0_kg_m3'], pc['G'], ph['d_m']
    U = math.sqrt(g * sc['beta_per_g_kg'] * ph['SA_mixed_layer_g_kg'] * d)
    ga = math.sqrt((ph['rho_p_kg_m3'] / rho0 - 1) * g * d ** 3) / ph['nu_m2_s']
    lo, hi = 1e-4, 1e3
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if mid * (1 + 0.15 * mid ** 0.687) < ga ** 2 / 18 else (lo, mid)
    checks = {
        'U_ref': (U, sc['U_ref_m_s']),
        'Re': (U * d / ph['nu_m2_s'], float(d24['Re'])),
        'Pe_T': (U * d / ph['kappa_T_m2_s'], pe[0]),
        'Pe_S': (U * d * ph['Sc_sim'] / ph['nu_m2_s'], pe[1]),
        'Pe_c': (U * d * ph['Sc_sim'] / ph['nu_m2_s'], pe[2]),
        'St': (ph['cp_J_kg_K'] * sc['DeltaT_K'] / ph['latent_J_kg'], float(d24['stefan'])),
        'G_star': (g * d / U ** 2, -vec(d24['grav'])[1]),
        'rho_ratio': (ph['rho_p_kg_m3'] / rho0, float(d24['rho_s'])),
        'Ga': (ga, sc['Ga']),
        'Re_p_SN': (0.5 * (lo + hi), sc['Re_p_SchillerNaumann']),
        'delta_T_d': (ph['kappa_T_m2_s'] / (ph['ustar_m_s'] * ph['Gamma_T']) / d, te['delta_T_d']),
        'delta_S_d': (ph['salt_diffusivity_physical_m2_s'] / (ph['ustar_m_s'] * ph['Gamma_S']) / d, te['delta_S_d']),
        'ell_T': (2 * te['delta_T_d'] / math.sqrt(math.pi), float(d24['sublayer_ell_T'])),
        'ell_S': (2 * te['delta_S_d'] / math.sqrt(math.pi), float(d24['sublayer_ell_S'])),
        's_i': (te['SA_interface_g_kg'] / ph['SA_mixed_layer_g_kg'], float(d24['sublayer_s_interface'])),
        'DeltaT': (ph['CT_mixed_layer_C'] - te['CT_interface_C'], sc['DeltaT_K']),
        'Pr': (ph['nu_m2_s'] / ph['kappa_T_m2_s'], sc['Pr']),
        'debris_fraction': (math.pi / 6 / (Lx * Lz), geo['lateral_period_debris_volume_fraction']),
    }
    for k, (calc, stored) in checks.items():
        report['recomputed'].append(dict(quantity=k, recomputed=calc, stored=stored,
                                         rel_diff=abs(calc - stored) / abs(stored)))
    # case.json numerics vs the deck (deck wins)
    nm = cj['numerics']
    for ck, dk in (('Cn', 'Cn'), ('melt_band_eps', 'melt_band_eps'), ('Pe_CH', 'Pe_CH'), ('darcy_tau', 'darcy_tau'),
                   ('max_dt', 'max_dt'), ('default_dt', 'default_dt'), ('cfl', 'cfl'), ('T_END', 'time_max'),
                   ('field_interval', 'output_time_interval'), ('yang_salt_transport', 'yang_salt_transport'),
                   ('liquid_referenced_salinity', 'liquid_referenced_salinity'), ('F_release', 'F_release')):
        for tag, dd in (('n24', d24), ('n32', d32)):
            if float(nm[ck]) != float(dd[dk]):
                report['case_json_vs_deck'].append(dict(run=tag, case_json_key=ck, case_json=nm[ck], deck_key=dk, deck=dd[dk]))
    for tag, dd in (('n24', d24), ('n32', d32)):
        for ck, dk in ((0, 'NXM'), (1, 'NYM'), (2, 'NZM')):
            if geo['N'][ck] != int(dd[dk]):
                report['case_json_vs_deck'].append(dict(run=tag, case_json_key=f'geometry.N[{ck}]', case_json=geo['N'][ck], deck_key=dk, deck=dd[dk]))
    worst = max(r['rel_diff'] for r in report['recomputed'])
    report['C3'] = dict(worst_rel_diff=worst, shared_equal=all(report['shared_deck_keys_equal'].values()),
                        passes=worst <= 1e-6 and all(report['shared_deck_keys_equal'].values()))
    out = HERE / 'results' / 'c3_consistency.json'
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(report, indent=1) + '\n')
    L.write()
    print(f'{len(L.data)} keys -> {L.path}')
    print(f"C3: worst recomputation rel diff {worst:.2e}; shared deck keys equal: {report['C3']['shared_equal']}; "
          f"case.json/deck disagreements: {len(report['case_json_vs_deck'])}")
    for r in sorted(report['recomputed'], key=lambda r: -r['rel_diff'])[:4]:
        print(f"   {r['quantity']:16s} {r['rel_diff']:.2e}")


if __name__ == '__main__':
    main()
