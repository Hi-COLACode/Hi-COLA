Python API
==========

Signatures and docstrings are generated from the checked-out source.
Functions without docstrings show their signatures only.

Backend launcher
----------------

.. autosummary::
   :toctree: generated
   :nosignatures:

   HiCOLA.backend.executable_path
   HiCOLA.backend.is_available
   HiCOLA.backend.run

Expression builder
------------------

.. autosummary::
   :toctree: generated
   :nosignatures:

   HiCOLA.Frontend.expression_builder.declare_symbols
   HiCOLA.Frontend.expression_builder.K_func
   HiCOLA.Frontend.expression_builder.G3_func
   HiCOLA.Frontend.expression_builder.G4_func
   HiCOLA.Frontend.expression_builder.sy
   HiCOLA.Frontend.expression_builder.Pde
   HiCOLA.Frontend.expression_builder.rhode
   HiCOLA.Frontend.expression_builder.omega_phi
   HiCOLA.Frontend.expression_builder.EprimeEODERHS
   HiCOLA.Frontend.expression_builder.EprimeEODERHS_safe
   HiCOLA.Frontend.expression_builder.phiprimeprimeODERHS
   HiCOLA.Frontend.expression_builder.fried_closure
   HiCOLA.Frontend.expression_builder.phiprimeprimeODERHS_safe
   HiCOLA.Frontend.expression_builder.A_func
   HiCOLA.Frontend.expression_builder.B2_func
   HiCOLA.Frontend.expression_builder.theta
   HiCOLA.Frontend.expression_builder.calE
   HiCOLA.Frontend.expression_builder.calP
   HiCOLA.Frontend.expression_builder.alpha0
   HiCOLA.Frontend.expression_builder.alpha1
   HiCOLA.Frontend.expression_builder.alpha2
   HiCOLA.Frontend.expression_builder.beta0
   HiCOLA.Frontend.expression_builder.calB
   HiCOLA.Frontend.expression_builder.calC
   HiCOLA.Frontend.expression_builder.beta_K
   HiCOLA.Frontend.expression_builder.coupling_factor_kmou
   HiCOLA.Frontend.expression_builder.coupling_factor_kmou_brax
   HiCOLA.Frontend.expression_builder.screening_kmou
   HiCOLA.Frontend.expression_builder.coupling_factor
   HiCOLA.Frontend.expression_builder.GG4_over_GN
   HiCOLA.Frontend.expression_builder.create_Horndeski
   HiCOLA.Frontend.expression_builder.create_kmouflage
   HiCOLA.Frontend.expression_builder.write_data_screencoupl

Numerical solver
----------------

.. autosummary::
   :toctree: generated
   :nosignatures:

   HiCOLA.Frontend.numerical_solver.nearest_index
   HiCOLA.Frontend.numerical_solver.comp_H_LCDM
   HiCOLA.Frontend.numerical_solver.comp_E_LCDM
   HiCOLA.Frontend.numerical_solver.comp_E_LCDM_DE
   HiCOLA.Frontend.numerical_solver.comp_Omega_r_LCDM
   HiCOLA.Frontend.numerical_solver.comp_Omega_m_LCDM
   HiCOLA.Frontend.numerical_solver.comp_Omega_m
   HiCOLA.Frontend.numerical_solver.comp_Omega_L_LCDM
   HiCOLA.Frontend.numerical_solver.comp_Omega_DE_LCDM
   HiCOLA.Frontend.numerical_solver.comp_E_prime_E_LCDM
   HiCOLA.Frontend.numerical_solver.comp_Omega_DE_prime_LCDM
   HiCOLA.Frontend.numerical_solver.comp_alpha_M_propto_Omega_DE_LCDM
   HiCOLA.Frontend.numerical_solver.comp_alpha_M_prime_propto_Omega_DE_LCDM
   HiCOLA.Frontend.numerical_solver.alpha_M_int_propto_Omega_DE_LCDM
   HiCOLA.Frontend.numerical_solver.comp_Meffsq_x2_x1_propto_Omega_DE_LCDM
   HiCOLA.Frontend.numerical_solver.comp_Omega_r_prime
   HiCOLA.Frontend.numerical_solver.comp_Omega_l_prime
   HiCOLA.Frontend.numerical_solver.comp_Omega_m_prime
   HiCOLA.Frontend.numerical_solver.fried1
   HiCOLA.Frontend.numerical_solver.fried_RHS_wrapper
   HiCOLA.Frontend.numerical_solver.comp_param_close
   HiCOLA.Frontend.numerical_solver.comp_primes
   HiCOLA.Frontend.numerical_solver.chi_over_delta
   HiCOLA.Frontend.numerical_solver.beta_DGP
   HiCOLA.Frontend.numerical_solver.coupling_DGP
   HiCOLA.Frontend.numerical_solver.chi_over_delta_DGP
   HiCOLA.Frontend.numerical_solver.coupling_kmou
   HiCOLA.Frontend.numerical_solver.coupling_kmou_brax
   HiCOLA.Frontend.numerical_solver.coupling_kmou_brax_EinsteinK
   HiCOLA.Frontend.numerical_solver.screening_kmou
   HiCOLA.Frontend.numerical_solver.run_solver
   HiCOLA.Frontend.numerical_solver.comp_almost_track
   HiCOLA.Frontend.numerical_solver.comp_E_dS_max
   HiCOLA.Frontend.numerical_solver.compute_growthfac_primes
   HiCOLA.Frontend.numerical_solver.solve_1stgrowth_factor

Parameter reader
----------------

.. autosummary::
   :toctree: generated
   :nosignatures:

   HiCOLA.Frontend.read_parameters.read_in_parameters
   HiCOLA.Frontend.read_parameters.read_in_scan_settings
   HiCOLA.Frontend.read_parameters.read_in_scan_parameters
   HiCOLA.Frontend.read_parameters.read_scan_result

Utilities
---------

.. autosummary::
   :toctree: generated
   :nosignatures:

   HiCOLA.Utilities.Other.support.write_data
   HiCOLA.Utilities.Other.support.write_data_coupl
   HiCOLA.Utilities.Other.support.write_data_screencoupl
   HiCOLA.Utilities.Other.support.write_all_data
   HiCOLA.Utilities.Other.support.write_data_flex
   HiCOLA.Utilities.Other.support.make_scan_array
   HiCOLA.Utilities.Other.support.generate_scan_array
   HiCOLA.Utilities.Other.support.ESS_dS_parameters
   HiCOLA.Utilities.Other.support.ESS_seed_to_direct_scanning_values
   HiCOLA.Utilities.Other.support.ESS_seed_to_column_scanning_values
   HiCOLA.Utilities.Other.support.ESS_direct_to_seed
   HiCOLA.Utilities.Other.support.ESS_seed_to_direct
   HiCOLA.Utilities.Other.support.renamer
   HiCOLA.Utilities.Other.support.nearest_index
   HiCOLA.Utilities.Other.support.comp_almost_track
   HiCOLA.Utilities.Other.support.comp_E_dS_max
   HiCOLA.Utilities.Other.support.compute_fphi
   HiCOLA.Utilities.Other.support.interpolate_common_domain
   HiCOLA.Utilities.Other.support.littleH_to_massH0
   HiCOLA.Utilities.Other.support.EinsteinToJordan
   HiCOLA.Utilities.Other.support.compute_growth
   HiCOLA.Utilities.Other.support.growth_factor_breakdown
   HiCOLA.Utilities.Other.support.import_pofk_by_z
   HiCOLA.Utilities.Other.support.import_breakdown
   HiCOLA.Utilities.Other.support.redshift_check
   HiCOLA.Utilities.Other.support.first_instance_cleaner
