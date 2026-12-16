import math
from pathlib import Path
import unittest

import xgems


GEMS3K_TESTS_DIR = Path(__file__).resolve().parent / "gems3k"
ALUSIO_LST = GEMS3K_TESTS_DIR / "AluSioMSA-Gibbsite-dat" / "Gibbsite-dat.lst"
CLAY_LST = GEMS3K_TESTS_DIR / "ClaySorp-Mont2tlNi01-dat" / "Mont2tlNi01-dat.lst"


class TestModernizedSorptionAPI(unittest.TestCase):
    """Tests xGEMS ChemicalEngine and ChemicalEngineDicts sorption APIs on AluSioMSA and ClaySorp."""

    def _run_and_verify_system(self, label: str, lst_path: Path, expected_min_surface_types: int):
        self.assertTrue(lst_path.is_file(), f"Missing test file set: {lst_path}")

        # 1. ChemicalEngine (C++ index-style API)
        engine = xgems.ChemicalEngine(str(lst_path))
        engine.setColdStart()
        status = engine.reequilibrate(False)
        self.assertIn(status, (0, 2), f"{label}: ChemicalEngine reequilibrate did not converge cleanly (status={status})")

        n_s_phases = engine.numSorptionPhases()
        n_s_species = engine.numSorptionSpecies()
        n_st_max = engine.numSurfaceTypes()
        n_ss_max = engine.numSurfaceSiteTypes()
        self.assertGreaterEqual(n_s_phases, 1)
        self.assertGreater(n_s_species, 0)
        self.assertGreaterEqual(n_st_max, expected_min_surface_types)
        self.assertGreater(n_ss_max, 0)

        print(f"\n=== {label} ({lst_path.name}) ===")
        print(
            f"status={status}, T={engine.temperature():.2f} K, P={engine.pressure():.1f} Pa, "
            f"pH={engine.pH():.6f}, IC={engine.ionicStrength():.6e} molal, "
            f"G={engine.systemGibbsEnergy():.6f} J, ez={engine.effectiveElectrolyteValency():.4f}"
        )
        print(
            f"Sorption phases: {n_s_phases}, Sorption species: {n_s_species}, "
            f"Max surface types: {n_st_max}, Max site types: {n_ss_max}"
        )

        # Print phase-level and surface-type-level results
        for ka in range(n_s_phases):
            iphase = engine.indexPhaseFromSorptionPhase(ka)
            pname = engine.phaseName(iphase)
            self.assertEqual(engine.indexSorptionPhase(iphase), ka)
            self.assertEqual(engine.indexSorptionPhase(pname), ka)
            self.assertEqual(
                engine.numSorptionSpeciesInPhase(ka),
                engine.numSorptionSpeciesInPhase(pname),
            )
            self.assertAlmostEqual(
                engine.sorbentSpecificSurfaceArea(ka),
                engine.sorbentSpecificSurfaceArea(pname),
                places=12,
            )
            self.assertAlmostEqual(
                engine.sorbentMassGrams(iphase),
                engine.sorbentMassGrams(pname),
                places=12,
            )
            self.assertAlmostEqual(
                engine.phaseCarrierMoles(iphase),
                engine.phaseCarrierMoles(pname),
                places=12,
            )
            print(
                f"  Sorption phase[{ka}] '{pname}' (iphase={iphase}): "
                f"mass={engine.sorbentMassGrams(iphase):.6g} g, "
                f"carrier={engine.phaseCarrierMoles(pname):.6g} mol, "
                f"SSA={engine.sorbentSpecificSurfaceArea(pname):.6g} m2/g, "
                f"Nsp={engine.numSorptionSpeciesInPhase(pname)}"
            )

            active_sts = 0
            for ist in range(n_st_max):
                f_area = engine.surfaceTypeAreaFraction(ka, ist)
                if f_area > 0.0:
                    active_sts += 1
                    print(
                        f"    SurfaceType[{ist}]: fArea={f_area:.4f}, "
                        f"EIL='{engine.eilModelCode(ka, ist)}', SACT='{engine.sactModelCode(ka, ist)}', "
                        f"C1/2/3=({engine.capacitanceC1(ka, ist):.4g}, {engine.capacitanceC2(ka, ist):.4g}, {engine.capacitanceC3(ka, ist):.4g}), "
                        f"C_D={engine.diffuseLayerCapacitance(ka, ist):.4g}, "
                        f"sigma0={engine.permanentChargeDensity(ka, ist):.4g}, "
                        f"CEC={engine.permanentChargeCapacity(ka, ist):.4g}, "
                        f"Psi(A/B/C/D/Z)=({engine.surfacePotentialA(ka, ist):.5f}, "
                        f"{engine.surfacePotentialB(ka, ist):.5f}, "
                        f"{engine.surfacePotentialC(ka, ist):.5f}, "
                        f"{engine.surfacePotentialD(ka, ist):.5f}, "
                        f"{engine.surfacePotentialZ(ka, ist):.5f}) V, "
                        f"Qmol(A/B/C/D)=({engine.surfaceChargeMolA(ka, ist):.4e}, "
                        f"{engine.surfaceChargeMolB(ka, ist):.4e}, "
                        f"{engine.surfaceChargeMolC(ka, ist):.4e}, "
                        f"{engine.surfaceChargeMolD(ka, ist):.4e}) mol, "
                        f"d(A/B/C/D/Z)=({engine.eilThicknessA(ka, ist):.4g}, "
                        f"{engine.eilThicknessB(ka, ist):.4g}, "
                        f"{engine.eilThicknessC(ka, ist):.4g}, "
                        f"{engine.diffuseLayerThickness(ka, ist):.4g}, "
                        f"{engine.slipPlaneThickness(ka, ist):.4g}) nm"
                    )
            self.assertGreaterEqual(active_sts, expected_min_surface_types)

            for iss in range(n_ss_max):
                dens = engine.siteDensity(ka, iss)
                cap = engine.siteCapacity(ka, iss)
                st_idx = engine.siteSurfaceType(ka, iss)
                if dens > 0.0 or cap > 0.0:
                    print(
                        f"    Site[{iss}]: st={st_idx}, density={dens:.6g}, capacity={cap:.6g}"
                    )

        # Verify sorption species indexing & activity coefficient decomposition
        for ja in range(n_s_species):
            isp = engine.indexSpeciesFromSorptionSpecies(ja)
            sname = engine.speciesName(isp)
            iph = engine.indexPhaseWithSpecies(isp)
            pname = engine.phaseName(iph)
            ka = engine.indexSorptionPhase(iph)
            self.assertEqual(engine.indexSorptionSpecies(isp, -1), ja)
            self.assertEqual(engine.indexSorptionSpecies(sname, ka), ja)
            self.assertEqual(engine.indexSorptionSpecies(sname, pname), ja)

            ist = engine.sorptionSpeciesSurfaceType(ja)
            iss = engine.sorptionSpeciesSiteType(ja)
            dent = engine.sorptionSpeciesDenticityCount(ja)
            idx2d = engine.indexSurfaceTypeForSorptionSpecies(ja)
            self.assertEqual(idx2d, ka * n_st_max + ist)
            self.assertAlmostEqual(engine.sorptionSpeciesLnSact(ja), engine.speciesLnSact(isp), places=12)
            self.assertAlmostEqual(engine.sorptionSpeciesLnExpF(ja), engine.speciesLnExpF(isp), places=12)
            self.assertAlmostEqual(engine.sorptionSpeciesLnCoulomb(ja), engine.speciesLnCoulomb(isp), places=12)

            qA = engine.surfaceSpeciesChargeA(ja)
            qB = engine.surfaceSpeciesChargeB(ja)
            qC = engine.surfaceSpeciesChargeC(ja)
            qBal = engine.surfaceSpeciesChargeBalance(ja)
            self.assertTrue(math.isfinite(qBal))

            print(
                f"  Species[{ja}] '{sname}' ({pname}): st={ist}, iss={iss}, dent={dent}, "
                f"n={engine.speciesAmount(isp):.6e} mol, "
                f"z(A,B,C;bal)=({qA:.3g},{qB:.3g},{qC:.3g};{qBal:.3g}), "
                f"sact='{engine.surfaceSpeciesSactCode(ja)}', "
                f"lnGam={engine.sorptionSpeciesLnActivityCoeff(ja):.5f} "
                f"[lnSACT={engine.sorptionSpeciesLnSact(ja):.5f}, "
                f"lnExpF={engine.sorptionSpeciesLnExpF(ja):.5f}, "
                f"lnCoul={engine.sorptionSpeciesLnCoulomb(ja):.5f}]"
            )

        # 2. ChemicalEngineDicts (Python dict/map API) & cross-check
        d = xgems.ChemicalEngineDicts(str(lst_path))
        self.assertEqual(d.num_sorption_phases(), n_s_phases)
        self.assertEqual(d.num_sorption_species(), n_s_species)
        self.assertEqual(d.num_surface_types(), n_st_max)
        self.assertAlmostEqual(d.effective_electrolyte_valency(), engine.effectiveElectrolyteValency(), places=12)
        self.assertAlmostEqual(d.pH, engine.pH(), places=4)

        pnames = d.sorption_phase_names()
        self.assertEqual(len(pnames), n_s_phases)
        ssas = d.sorbent_specific_surface_areas()
        masses = d.sorbent_masses_grams()
        carriers = d.sorption_carrier_moles()
        area_fracs = d.surface_type_area_fractions()
        eil_codes = d.eil_model_codes()
        sact_codes = d.sact_model_codes()
        psi_a = d.surface_potentials_A()
        psi_b = d.surface_potentials_B()
        psi_d = d.surface_potentials_D()
        psi_z = d.surface_potentials_Z()
        q_a = d.surface_charges_mol_A()
        q_d = d.surface_charges_mol_D()
        cd_map = d.diffuse_layer_capacitances()
        ln_gam = d.sorption_species_ln_activity_coeffs()
        ln_sact = d.sorption_species_ln_sact()
        ln_coul = d.sorption_species_ln_coulomb()
        denticities = d.sorption_species_denticities()
        xfts = d.surface_type_species_moles()
        dfts = d.occupied_surface_sites_moles()

        for ka in range(n_s_phases):
            pname = pnames[ka]
            self.assertAlmostEqual(ssas[pname], engine.sorbentSpecificSurfaceArea(pname), places=12)
            self.assertAlmostEqual(masses[pname], engine.sorbentMassGrams(pname), places=8)
            self.assertAlmostEqual(carriers[pname], engine.phaseCarrierMoles(pname), places=8)
            self.assertGreaterEqual(len(area_fracs[pname]), expected_min_surface_types)
            for ist, frac in area_fracs[pname].items():
                self.assertAlmostEqual(frac, engine.surfaceTypeAreaFraction(ka, ist), places=12)
                self.assertEqual(eil_codes[pname][ist], engine.eilModelCode(ka, ist))
                self.assertEqual(sact_codes[pname][ist], engine.sactModelCode(ka, ist))
                self.assertAlmostEqual(psi_a[pname][ist], engine.surfacePotentialA(ka, ist), places=6)
                self.assertAlmostEqual(psi_b[pname][ist], engine.surfacePotentialB(ka, ist), places=6)
                self.assertAlmostEqual(psi_d[pname][ist], engine.surfacePotentialD(ka, ist), places=6)
                self.assertAlmostEqual(psi_z[pname][ist], engine.surfacePotentialZ(ka, ist), places=6)
                self.assertAlmostEqual(q_a[pname][ist], engine.surfaceChargeMolA(ka, ist), places=8)
                self.assertAlmostEqual(q_d[pname][ist], engine.surfaceChargeMolD(ka, ist), places=8)
                self.assertAlmostEqual(cd_map[pname][ist], engine.diffuseLayerCapacitance(ka, ist), places=6)
                self.assertAlmostEqual(
                    xfts[pname][ist],
                    engine.surfaceTypeSpeciesMoles(ka, ist),
                    places=12,
                )

        for ja in range(n_s_species):
            isp = engine.indexSpeciesFromSorptionSpecies(ja)
            sname = engine.speciesName(isp)
            pname = engine.phaseName(engine.indexPhaseWithSpecies(isp))
            self.assertIn(sname, ln_gam[pname])
            self.assertAlmostEqual(ln_gam[pname][sname], engine.sorptionSpeciesLnActivityCoeff(ja), places=5)
            self.assertAlmostEqual(ln_sact[pname][sname], engine.sorptionSpeciesLnSact(ja), places=5)
            self.assertAlmostEqual(ln_coul[pname][sname], engine.sorptionSpeciesLnCoulomb(ja), places=5)
            if engine.sorptionSpeciesDenticityCount(ja) > 0:
                self.assertIn(sname, denticities[pname])

        self.assertIsInstance(xfts, dict)
        self.assertIsInstance(dfts, dict)

        return engine, d

    def test_alusio_gibbsite_system(self):
        engine, d = self._run_and_verify_system(
            "AluSioMSA-Gibbsite", ALUSIO_LST, expected_min_surface_types=1
        )
        # Test setters + reequilibration via both ChemicalEngine and ChemicalEngineDicts
        pnames = d.sorption_phase_names()
        pname = pnames[0]
        old_ssa = engine.sorbentSpecificSurfaceArea(0)
        new_ssa = old_ssa * 1.25
        engine.setSorbentSpecificSurfaceArea(0, new_ssa)
        self.assertAlmostEqual(engine.sorbentSpecificSurfaceArea(0), new_ssa, places=12)
        self.assertIn(engine.reequilibrate(), (0, 2))

        d_mod = xgems.ChemicalEngineDicts(str(ALUSIO_LST))
        d_mod.set_sorbent_specific_surface_area(pname, new_ssa)
        self.assertAlmostEqual(d_mod.sorbent_specific_surface_areas()[pname], new_ssa, places=12)
        c1_orig = d_mod.capacitances_C1()[pname][0]
        if c1_orig > 0.0:
            d_mod.set_capacitance_C1(pname, 0, c1_orig * 1.2)
            self.assertAlmostEqual(d_mod.capacitances_C1()[pname][0], c1_orig * 1.2, places=12)
        d_mod.reequilibrate()
        print(
            f"  [Modified SSA={new_ssa:.4g}] AluSioMSA-Gibbsite reequilibrated: "
            f"pH={d_mod.pH:.6f}, Psi={d_mod.surface_potentials_A()[pname]}"
        )

    def test_claysorp_mont2tl_system(self):
        engine, d = self._run_and_verify_system(
            "ClaySorp-Mont2tlNi01 (2 surface types: NEM + 3TL)",
            CLAY_LST,
            expected_min_surface_types=2,
        )
        pnames = d.sorption_phase_names()
        pname = pnames[0]
        eil_codes = d.eil_model_codes()[pname]
        self.assertGreaterEqual(len(eil_codes), 2)
        self.assertEqual(len(set(eil_codes.values())), 2, f"Expected two distinct EIL models, got {eil_codes}")

        # Exercise setter on slip-plane fraction & Tournassat/capacitance and reequilibrate
        d_mod = xgems.ChemicalEngineDicts(str(CLAY_LST))
        for ist, c1_val in d_mod.capacitances_C1()[pname].items():
            if c1_val > 0.0:
                d_mod.set_capacitance_C1(pname, ist, c1_val * 1.1)
                self.assertAlmostEqual(d_mod.capacitances_C1()[pname][ist], c1_val * 1.1, places=12)
        d_mod.reequilibrate()
        print(
            f"  [Modified C1 +10%] ClaySorp-Mont2tlNi01 reequilibrated: "
            f"pH={d_mod.pH:.6f}, Psi_A={d_mod.surface_potentials_A()[pname]}, "
            f"Psi_D={d_mod.surface_potentials_D()[pname]}"
        )

    def test_tournassat_tce_spillover_api(self):
        # 1. Baseline SC_TLM run via ChemicalEngine
        eng_tlm = xgems.ChemicalEngine(str(CLAY_LST))
        eng_tlm.setColdStart()
        self.assertIn(eng_tlm.reequilibrate(False), (0, 2))
        ka = eng_tlm.indexSorptionPhase("Mont2tlm")
        self.assertGreaterEqual(ka, 0)
        psi_d_tlm = eng_tlm.surfacePotentialD(ka, 1)

        # 2. ChemicalEngine SC_TCE ('E') + Tournassat A1/A2/A3 getters & setters
        eng = xgems.ChemicalEngine(str(CLAY_LST))
        eng.setEilModelCode(ka, 1, "E")
        eng.setTournassatA1(ka, 1, 1.4)
        eng.setTournassatA2(ka, 1, 11.0)
        eng.setTournassatA3(ka, 1, -0.02)

        self.assertEqual(eng.eilModelCode(ka, 1), "E")
        self.assertAlmostEqual(eng.tournassatA1(ka, 1), 1.4, places=12)
        self.assertAlmostEqual(eng.tournassatA2(ka, 1), 11.0, places=12)
        self.assertAlmostEqual(eng.tournassatA3(ka, 1), -0.02, places=12)

        eng.setColdStart()
        self.assertIn(eng.reequilibrate(False), (0, 2))
        psi_c_spill = eng.surfacePotentialC(ka, 1)
        psi_d_spill = eng.surfacePotentialD(ka, 1)
        self.assertAlmostEqual(psi_c_spill, psi_d_spill, places=12)
        self.assertLess(psi_d_spill, psi_d_tlm - 1e-3)

        # Setting a3 = 0.0 disables spillover offset while keeping 2D-PB A1/A2
        eng.setTournassatA3(ka, 1, 0.0)
        self.assertAlmostEqual(eng.tournassatA3(ka, 1), 0.0, places=12)
        eng.setColdStart()
        self.assertIn(eng.reequilibrate(False), (0, 2))
        psi_d_nospill = eng.surfacePotentialD(ka, 1)
        self.assertLess(psi_d_spill, psi_d_nospill - 1e-3)

        # 3. ChemicalEngineDicts SC_TCE ('E') + tournassat_A1..A3 getters & setters
        d = xgems.ChemicalEngineDicts(str(CLAY_LST))
        pname = d.sorption_phase_names()[ka]
        d.set_eil_model_code(pname, 1, "E")
        d.set_tournassat_A1(pname, 1, 1.4)
        d.set_tournassat_A2(pname, 1, 11.0)
        d.set_tournassat_A3(pname, 1, -0.02)

        self.assertEqual(d.eil_model_codes()[pname][1], "E")
        self.assertAlmostEqual(d.tournassat_A1()[pname][1], 1.4, places=12)
        self.assertAlmostEqual(d.tournassat_A2()[pname][1], 11.0, places=12)
        self.assertAlmostEqual(d.tournassat_A3()[pname][1], -0.02, places=12)

        d.cold_start()
        d.reequilibrate(False)
        self.assertAlmostEqual(
            d.surface_potentials_C()[pname][1],
            d.surface_potentials_D()[pname][1],
            places=12,
        )
        self.assertAlmostEqual(d.surface_potentials_D()[pname][1], psi_d_spill, places=6)

        # 4. zeffMode / setZeffMode and dict wrappers (I2-02)
        orig_mode = eng.zeffMode(ka)
        for m in ("N", "4", "3", "2", "1", "C", "G"):
            eng.setZeffMode(ka, m)
            self.assertEqual(eng.zeffMode(ka), m)
        eng.setZeffMode(ka, orig_mode)

        d.set_zeff_mode(pname, "G")
        self.assertEqual(d.zeff_modes()[pname], "G")
        d.cold_start()
        d.reequilibrate(False)
        d.set_zeff_mode(pname, orig_mode)

        # 5. W-18 pore-confined Donnan volume coupling
        g_eng = xgems.ChemicalEngine(str(ALUSIO_LST))
        g_eng.reequilibrate(False)
        ka_g = 0
        self.assertAlmostEqual(g_eng.donnan_pore_fraction(ka_g), 0.0, places=12)
        xdl_default = g_eng.diffuseLayerThickness(ka_g, 0)
        vw_m3 = g_eng.phaseVolume(0)
        area_m2 = (
            g_eng.sorbentMassGrams(g_eng.indexPhaseFromSorptionPhase(ka_g))
            * g_eng.sorbentSpecificSurfaceArea(ka_g)
            * g_eng.surfaceTypeAreaFraction(ka_g, 0)
        )
        d_dilute = g_eng.donnan_thickness_nm(ka_g, 0, 2.0, 1.0)
        v_dilute = g_eng.donnan_volume_m3(ka_g, 0, 2.0, 1.0)
        self.assertGreater(d_dilute, 0.0)
        self.assertAlmostEqual(v_dilute, area_m2 * d_dilute * 1e-9, places=12)

        tiny_frac = 1e-4
        expected_cap_nm = (tiny_frac * vw_m3 / area_m2) * 1e9
        self.assertAlmostEqual(
            g_eng.donnan_thickness_nm(ka_g, 0, 2.0, tiny_frac), expected_cap_nm, places=6
        )
        self.assertAlmostEqual(
            g_eng.donnan_volume_m3(ka_g, 0, 2.0, tiny_frac), tiny_frac * vw_m3, places=12
        )

        g_eng.set_donnan_pore_fraction(ka_g, tiny_frac, 2.0)
        self.assertAlmostEqual(g_eng.donnan_pore_fraction(ka_g), tiny_frac, places=12)
        self.assertAlmostEqual(g_eng.donnan_debye_multiplier(ka_g), 2.0, places=12)
        g_eng.reequilibrate(False)
        self.assertAlmostEqual(
            g_eng.diffuseLayerThickness(ka_g, 0), expected_cap_nm, places=4
        )
        g_eng.set_donnan_pore_fraction(ka_g, 0.0, 0.0)
        g_eng.reequilibrate(False)
        self.assertAlmostEqual(
            g_eng.diffuseLayerThickness(ka_g, 0), xdl_default, places=9
        )

        gd = xgems.ChemicalEngineDicts(str(ALUSIO_LST))
        gd.reequilibrate(False)
        gpname = gd.sorption_phase_names()[0]
        gd.set_donnan_pore_fraction(gpname, tiny_frac, 2.0)
        self.assertAlmostEqual(gd.donnan_pore_fractions()[gpname], tiny_frac, places=12)
        self.assertAlmostEqual(gd.donnan_debye_multipliers()[gpname], 2.0, places=12)
        self.assertAlmostEqual(
            gd.donnan_thicknesses_nm(2.0, tiny_frac)[gpname][0], expected_cap_nm, places=6
        )
        self.assertAlmostEqual(
            gd.donnan_volumes_m3(2.0, tiny_frac)[gpname][0], tiny_frac * vw_m3, places=12
        )


if __name__ == "__main__":
    unittest.main()
