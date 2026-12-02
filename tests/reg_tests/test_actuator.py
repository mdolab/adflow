# built-ins
import unittest
import numpy as np
import os
import copy
import shutil
import tempfile

# need to import mpi4py for dot product tests
from mpi4py import MPI

# MACH classes
from adflow import ADFLOW
from idwarp import USMesh
from pygeo import DVGeometry
from adflow import ADFLOW_C

# import the testing utilities
import reg_test_utils as utils
from reg_default_options import adflowDefOpts
from reg_aeroproblems import ap_actuator_pipe, ap_actuator_overset
import reg_test_classes

baseDir = os.path.dirname(os.path.abspath(__file__))


class ActuatorBasicTests(reg_test_classes.RegTest):
    """
    Tests for the actuator zone.
    """

    N_PROCS = 2
    ref_file = "actuator_tests.json"

    def setUp(self):
        super().setUp()

        self.options = {
            "gridfile": os.path.join(baseDir, "../../input_files/actuator_test_pipe.cgns"),
            # the restart file was ran with thrust = 600 N and heat = 1e5 W
            "restartfile": os.path.join(baseDir, "../../input_files/actuator_test_pipe.cgns"),
            "writevolumesolution": False,
            "writesurfacesolution": False,
            "writetecplotsurfacesolution": False,
            "mgcycle": "sg",
            "ncycles": 1000,
            "useanksolver": True,
            "usenksolver": True,
            "anksecondordswitchtol": 1e-2,
            "nkswitchtol": 1e-4,
            "volumevariables": ["temp", "mach", "resrho"],
            "surfacevariables": ["temp", "vx", "vy", "vz", "p", "ptloss", "mach", "rho"],
            "equationType": "Euler",
            "l2convergence": 1e-13,
            "adjointl2convergence": 1e-13,
        }

        options = copy.copy(adflowDefOpts)
        options["outputdirectory"] = os.path.join(baseDir, options["outputdirectory"])
        options.update(self.options)

        CFDSolver = ADFLOW(options=options)

        CFDSolver.addFunction("mdot", "inlet", name="mdot_in")
        CFDSolver.addFunction("mdot", "outlet", name="mdot_out")

        CFDSolver.addFunction("aavgptot", "outlet", name="aavgptot_out")
        CFDSolver.addFunction("aavgptot", "inlet", name="aavgptot_in")

        CFDSolver.addFunction("mavgttot", "outlet", name="mavgttot_out")
        CFDSolver.addFunction("mavgttot", "inlet", name="mavgttot_in")

        CFDSolver.addFunction("aavgps", "outlet", name="aavgps_out")
        CFDSolver.addFunction("aavgps", "inlet", name="aavgps_in")

        CFDSolver.addFunction("area", "inlet", name="area_in")
        CFDSolver.addFunction("area", "outlet", name="area_out")

        CFDSolver.addFunction("mavgvx", "inlet", name="mavgvx_in")
        CFDSolver.addFunction("mavgvx", "outlet", name="mavgvx_out")

        CFDSolver.addFunction("forcexpressure", "inlet", name="forcexpressure_in")
        CFDSolver.addFunction("forcexpressure", "outlet", name="forcexpressure_out")

        CFDSolver.addFunction("forcexmomentum", "inlet", name="forcexmomentum_in")
        CFDSolver.addFunction("forcexmomentum", "outlet", name="forcexmomentum_out")

        CFDSolver.addFunction("mavgvi", "inlet", name="mavgvi_in")
        CFDSolver.addFunction("mavgvi", "outlet", name="mavgvi_out")

        self.CFDSolver = CFDSolver

        # this is imported from reg_aeroproblems utility script
        self.ap = ap_actuator_pipe

        actuatorFile = os.path.join(baseDir, "../../input_files/actuator_test_disk.xyz")
        self.CFDSolver.addActuatorRegion(
            actuatorFile,
            np.array([0, 0, 0]),
            np.array([1, 0, 0]),
            "actuator_region",
            # we will set these individually in the tests below
            thrust=0.0,
            torque=0.0,
            heat=0.0,
        )

        # add thrust and heat as AP DVs
        self.ap.setBCVar("Thrust", 0.0, "actuator_region")
        self.ap.addDV("Thrust", family="actuator_region", units="N", name="thrust")

        self.ap.setBCVar("Heat", 0.0, "actuator_region")
        self.ap.addDV("Heat", family="actuator_region", units="J/s", name="heat")

        # also add flowpower as an AZ function
        CFDSolver.addFunction("flowpower", "actuator_region", name="flowpower_az")

    def test_actuator_thrust(self):
        """Tests if the correct amount of momentum is added to the flow by the actuator"""

        # set the az force
        az_force = 600.0
        # need to set all dvs because training may re-use leftover dvs from a previous test
        self.ap.setDesignVars({"thrust": az_force, "heat": 0.0})

        self.CFDSolver(self.ap)

        # check if solution failed
        self.assert_solution_failure()

        funcs = {}
        self.CFDSolver.evalFunctions(self.ap, funcs)

        # negate mdot out because of the normal, mdot in is already positive
        mdot_i = funcs[self.ap.name + "_mdot_in"]
        mdot_o = -funcs[self.ap.name + "_mdot_out"]

        vx_i = funcs[self.ap.name + "_mavgvx_in"]
        vx_o = funcs[self.ap.name + "_mavgvx_out"]

        area_i = funcs[self.ap.name + "_area_in"]
        area_o = funcs[self.ap.name + "_area_out"]

        aavgps_i = funcs[self.ap.name + "_aavgps_in"]
        aavgps_o = funcs[self.ap.name + "_aavgps_out"]

        ttot_i = funcs[self.ap.name + "_mavgttot_in"]
        ttot_o = funcs[self.ap.name + "_mavgttot_out"]

        # also get the pressure and momentum forces directly from CFD
        fp_i = funcs[self.ap.name + "_forcexpressure_in"]
        fp_o = funcs[self.ap.name + "_forcexpressure_out"]

        fm_i = funcs[self.ap.name + "_forcexmomentum_in"]
        fm_o = funcs[self.ap.name + "_forcexmomentum_out"]

        #####################
        # TEST MOMENTUM ADDED
        #####################

        # this is the analytical force based on primitive values (like mdot, ps etc)
        my_force = mdot_o * vx_o + aavgps_o * area_o - (mdot_i * vx_i + aavgps_i * area_i)

        # this is the force computed by the momentum integration directly from CFD
        # just sum these up, the forces contain the correct normals from CFD
        cfd_force = fp_o + fm_o + fp_i + fm_i

        # The low accuracy is because the integrated quantities don't have a lot of precision
        np.testing.assert_allclose(my_force, az_force, rtol=1e-3)
        np.testing.assert_allclose(cfd_force, az_force, rtol=1e-3)

        ##################
        # TEST POWER ADDED
        ##################

        # this is the integration done in the AZ
        az_power = funcs[self.ap.name + "_flowpower_az"]

        # this is the energy balance of the control volume.
        # Cp of air is taken as 1004.5 J/kg
        my_power = 1004.5 * (mdot_o * ttot_o - mdot_i * ttot_i)

        # the tolerance is slightly worse but not terrible
        np.testing.assert_allclose(my_power, az_power, rtol=1.5e-3)

    def test_actuator_heat(self):
        """Tests if the correct amount of heat is added to the flow by the actuator"""

        # set the az heat
        az_heat = 1e5
        # need to set all dvs because training may re-use leftover dvs from a previous test
        self.ap.setDesignVars({"thrust": 0.0, "heat": az_heat})

        self.CFDSolver(self.ap)

        # check if solution failed
        self.assert_solution_failure()

        funcs = {}
        self.CFDSolver.evalFunctions(self.ap, funcs)

        # negate mdot out because of the normal, mdot in is already positive
        mdot_i = funcs[self.ap.name + "_mdot_in"]
        mdot_o = -funcs[self.ap.name + "_mdot_out"]

        vx_i = funcs[self.ap.name + "_mavgvx_in"]
        vx_o = funcs[self.ap.name + "_mavgvx_out"]

        area_i = funcs[self.ap.name + "_area_in"]
        area_o = funcs[self.ap.name + "_area_out"]

        aavgps_i = funcs[self.ap.name + "_aavgps_in"]
        aavgps_o = funcs[self.ap.name + "_aavgps_out"]

        ttot_i = funcs[self.ap.name + "_mavgttot_in"]
        ttot_o = funcs[self.ap.name + "_mavgttot_out"]

        # also get the pressure and momentum forces directly from CFD
        fp_i = funcs[self.ap.name + "_forcexpressure_in"]
        fp_o = funcs[self.ap.name + "_forcexpressure_out"]

        fm_i = funcs[self.ap.name + "_forcexmomentum_in"]
        fm_o = funcs[self.ap.name + "_forcexmomentum_out"]

        #####################
        # TEST MOMENTUM ADDED
        #####################

        # this is the analytical force based on primitive values (like mdot, ps etc)
        my_force = mdot_o * vx_o + aavgps_o * area_o - (mdot_i * vx_i + aavgps_i * area_i)

        # this is the force computed by the momentum integration directly from CFD
        # just sum these up, the forces contain the correct normals from CFD
        cfd_force = fp_o + fm_o + fp_i + fm_i

        # the true value is 0. However, we get an error around 0.07964251
        # because of accumulated integration/convergence/precision errors.
        np.testing.assert_allclose(my_force, 0.0, atol=0.08)
        np.testing.assert_allclose(cfd_force, 0.0, atol=0.08)

        ##################
        # TEST POWER ADDED
        ##################

        # this is the total energy rise based on total temperature
        cfd_heat = 1004.5 * (mdot_o * ttot_o - mdot_i * ttot_i)

        # the tolerance is slightly worse but not terrible
        np.testing.assert_allclose(cfd_heat, az_heat, rtol=1.5e-3)

    def test_actuator_thrust_and_heat(self):
        """Tests if the correct amount of momentum and heat is added to the flow by the actuator"""

        # set the az force
        az_force = 600.0
        az_heat = 1e5
        self.ap.setDesignVars({"thrust": az_force, "heat": az_heat})

        self.CFDSolver(self.ap)

        # check if solution failed
        self.assert_solution_failure()

        funcs = {}
        self.CFDSolver.evalFunctions(self.ap, funcs)

        # negate mdot out because of the normal, mdot in is already positive
        mdot_i = funcs[self.ap.name + "_mdot_in"]
        mdot_o = -funcs[self.ap.name + "_mdot_out"]

        vx_i = funcs[self.ap.name + "_mavgvx_in"]
        vx_o = funcs[self.ap.name + "_mavgvx_out"]

        area_i = funcs[self.ap.name + "_area_in"]
        area_o = funcs[self.ap.name + "_area_out"]

        aavgps_i = funcs[self.ap.name + "_aavgps_in"]
        aavgps_o = funcs[self.ap.name + "_aavgps_out"]

        ttot_i = funcs[self.ap.name + "_mavgttot_in"]
        ttot_o = funcs[self.ap.name + "_mavgttot_out"]

        # also get the pressure and momentum forces directly from CFD
        fp_i = funcs[self.ap.name + "_forcexpressure_in"]
        fp_o = funcs[self.ap.name + "_forcexpressure_out"]

        fm_i = funcs[self.ap.name + "_forcexmomentum_in"]
        fm_o = funcs[self.ap.name + "_forcexmomentum_out"]

        #####################
        # TEST MOMENTUM ADDED
        #####################

        # this is the analytical force based on primitive values (like mdot, ps etc)
        my_force = mdot_o * vx_o + aavgps_o * area_o - (mdot_i * vx_i + aavgps_i * area_i)

        # this is the force computed by the momentum integration directly from CFD
        # just sum these up, the forces contain the correct normals from CFD
        cfd_force = fp_o + fm_o + fp_i + fm_i

        # The low accuracy is because the integrated quantities don't have a lot of precision
        np.testing.assert_allclose(my_force, az_force, rtol=1e-3)
        np.testing.assert_allclose(cfd_force, az_force, rtol=1e-3)

        ##################
        # TEST POWER ADDED
        ##################

        # this is the integration done in the AZ plus the heat added by us
        az_power = funcs[self.ap.name + "_flowpower_az"] + az_heat

        # this is the energy balance of the control volume.
        # Cp of air is taken as 1004.5 J/kg
        my_power = 1004.5 * (mdot_o * ttot_o - mdot_i * ttot_i)

        # the tolerance is slightly worse but not terrible
        np.testing.assert_allclose(my_power, az_power, rtol=1.5e-3)

        #################
        # TEST STATE NORM
        #################
        utils.assert_states_allclose(self.handler, self.CFDSolver)

        ################
        # TEST ALL FUNCS
        ################
        self.handler.root_print("all functionals")
        self.handler.root_add_dict("all functionals", funcs, rtol=1e-12, atol=1e-12)

    def test_actuator_adjoint(self):
        """Tests if the adjoint sensitivities are correct for the AZ DVs"""

        # define user functions
        my_force_functions = [
            "mdot_in",
            "mdot_out",
            "mavgvx_in",
            "mavgvx_out",
            "area_in",
            "area_out",
            "aavgps_in",
            "aavgps_out",
        ]
        cfd_force_functions = [
            "forcexpressure_in",
            "forcexpressure_out",
            "forcexmomentum_in",
            "forcexmomentum_out",
        ]
        my_power_functions = [
            "mdot_in",
            "mdot_out",
            "mavgttot_in",
            "mavgttot_out",
        ]

        def f_my_force(funcs):
            mdot_i = funcs["mdot_in"]
            mdot_o = -funcs["mdot_out"]

            vx_i = funcs["mavgvx_in"]
            vx_o = funcs["mavgvx_out"]

            area_i = funcs["area_in"]
            area_o = funcs["area_out"]

            aavgps_i = funcs["aavgps_in"]
            aavgps_o = funcs["aavgps_out"]

            funcs["my_force"] = mdot_o * vx_o + aavgps_o * area_o - (mdot_i * vx_i + aavgps_i * area_i)
            return funcs

        def f_cfd_force(funcs):
            fp_i = funcs["forcexpressure_in"]
            fp_o = funcs["forcexpressure_out"]

            fm_i = funcs["forcexmomentum_in"]
            fm_o = funcs["forcexmomentum_out"]

            funcs["cfd_force"] = fp_o + fm_o + fp_i + fm_i
            return funcs

        def f_my_power(funcs):
            mdot_i = funcs["mdot_in"]
            mdot_o = -funcs["mdot_out"]

            ttot_i = funcs["mavgttot_in"]
            ttot_o = funcs["mavgttot_out"]

            funcs["my_power"] = 1004.5 * (mdot_o * ttot_o - mdot_i * ttot_i)
            return funcs

        self.CFDSolver.addUserFunction("my_force", my_force_functions, f_my_force)
        self.CFDSolver.addUserFunction("cfd_force", cfd_force_functions, f_cfd_force)
        self.CFDSolver.addUserFunction("my_power", my_power_functions, f_my_power)

        # set the az force
        az_force = 0.0
        az_heat = 1e5
        self.ap.setDesignVars({"thrust": az_force, "heat": az_heat})

        self.CFDSolver(self.ap)

        # check if solution failed
        self.assert_solution_failure()

        funcs = {}
        funcsSens = {}
        # self.CFDSolver.evalFunctions(self.ap, funcs)
        self.CFDSolver.evalFunctions(self.ap, funcs, evalFuncs=["my_force", "cfd_force", "my_power", "mavgvi_out"])
        self.CFDSolver.evalFunctionsSens(
            self.ap, funcsSens, evalFuncs=["my_force", "cfd_force", "my_power", "mavgvi_out"]
        )
        # check if adjoint failed
        self.assert_adjoint_failure()

        #####################
        # TEST MOMENTUM ADDED
        #####################

        # we test these w.r.t. thrust and heat analytically
        # The low accuracy is because the integrated quantities don't have a lot of precision

        np.testing.assert_allclose(funcsSens["actuator_pipe_my_force"]["thrust"], 1, rtol=1e-3)
        np.testing.assert_allclose(funcsSens["actuator_pipe_cfd_force"]["thrust"], 1, rtol=1e-3)

        # heat addition should not affect these
        np.testing.assert_allclose(funcsSens["actuator_pipe_my_force"]["heat"] + 100, 100, rtol=1e-3)
        np.testing.assert_allclose(funcsSens["actuator_pipe_cfd_force"]["heat"] + 100, 100, rtol=1e-3)

        # also test the actual values from the ref file
        self.handler.root_print("my_force sens")
        self.handler.root_add_dict("my_force sens", funcsSens["actuator_pipe_my_force"], rtol=1e-12, atol=1e-12)

        self.handler.root_print("cfd_force sens")
        self.handler.root_add_dict("cfd_force sens", funcsSens["actuator_pipe_cfd_force"], rtol=1e-12, atol=1e-12)

        ##################
        # TEST POWER ADDED
        ##################

        # analytically test heat addition
        # this should be equal to one because we are not adding any thrust in this test.
        # if we also added thrust, addition of heat would affect flow power integration
        # due to the changes in the flowfield and as a result the derivative would not be one.
        # flowpower is more complicated here so we just check with json reference
        np.testing.assert_allclose(funcsSens["actuator_pipe_my_power"]["heat"], 1, rtol=1e-3)

        # test values with the ref file
        self.handler.root_print("my_power sens")
        self.handler.root_add_dict("my_power sens", funcsSens["actuator_pipe_my_power"], rtol=1e-12, atol=1e-12)

        # test mavgvi
        self.handler.root_print("mavgvi sens")
        self.handler.root_add_dict("mavgvi sens", funcsSens["actuator_pipe_mavgvi_out"], rtol=1e-12, atol=1e-12)

    def test_actuator_flowpower_adjoint(self):
        """We test this adjoint separately because we need to have a finite thrust for this to actually test"""

        # set the az force
        az_force = 600.0
        az_heat = 1e5
        self.ap.setDesignVars({"thrust": az_force, "heat": az_heat})

        self.CFDSolver(self.ap)

        # check if solution failed
        self.assert_solution_failure()

        funcs = {}
        funcsSens = {}
        self.CFDSolver.evalFunctions(self.ap, funcs)
        self.CFDSolver.evalFunctionsSens(self.ap, funcsSens, evalFuncs=["flowpower_az"])

        #############################
        # TEST FLOW POWER INTEGRATION
        #############################

        self.handler.root_print("flowpower sens")
        self.handler.root_add_dict("flowpower sens", funcsSens["actuator_pipe_flowpower_az"], rtol=1e-12, atol=1e-12)

    def test_actuator_partials(self):
        az_force = 600.0
        az_heat = 1e5
        # need to set all dvs because training may re-use leftover dvs from a previous test
        self.ap.setDesignVars({"thrust": az_force, "heat": az_heat})

        self.CFDSolver(self.ap)

        # check if solution failed
        self.assert_solution_failure()

        #############
        # TEST FWD AD
        #############

        # save these for the dot product tests
        resDot = {}

        for DV in self.ap.DVs.values():
            # regular aero DVs do not need the family name, but the BC names do require the fam names
            xDvDot = {DV.key + "_actuator_region": 1}

            resDot[DV.key] = self.CFDSolver.computeJacobianVectorProductFwd(
                xDvDot=xDvDot,
                # actuator changes only affect residuals
                residualDeriv=True,
            )

            self.handler.root_print("||dR/d%s||" % DV.key)
            self.handler.par_add_norm("||dR/d%s||" % DV.key, resDot[DV.key], rtol=1e-12, atol=1e-12)

        #############
        # TEST BWD AD
        #############

        # we are only interested in checking the xDvBar result here
        dwBar = self.CFDSolver.getStatePerturbation(123)
        xDvBar = self.CFDSolver.computeJacobianVectorProductBwd(resBar=dwBar, xDvDerivAero=True)

        for DV in self.ap.DVs.values():
            self.handler.root_print("||dR/d%s^T||" % DV.key)
            self.handler.root_add_val("||dR/d%s^T||" % DV.key, xDvBar[DV.key.lower()], rtol=1e-12, atol=1e-12)

        ###############
        # TEST DOT PROD
        ###############

        for DV in self.ap.DVs.values():
            # this product is already the same on all procs because adflow handles comm for xDvBar
            first = np.dot(xDvBar[DV.key.lower()], 1.0)
            # we need to reduce the resDot dot dwBar ourselves
            secondLocal = np.dot(resDot[DV.key], dwBar)
            second = self.CFDSolver.comm.allreduce(secondLocal, op=MPI.SUM)

            # compare the final products
            np.testing.assert_array_almost_equal(first, second, decimal=14)

    def test_actuator_partials_warp(self):
        az_force = 600.0
        az_heat = 1e5

        self.ap.setDesignVars({"thrust": az_force, "heat": az_heat})

        ffd_file = os.path.join(baseDir, "../../input_files/actuator_test_ffd.xyz")
        DVGeo = DVGeometry(ffd_file)
        DVGeo.addLocalDV("xdir", lower=-0.5, upper=0.5, axis="x", scale=1.0)
        DVGeo.addLocalDV("ydir", lower=-0.5, upper=0.5, axis="y", scale=1.0)
        DVGeo.addLocalDV("zdir", lower=-0.5, upper=0.5, axis="z", scale=1.0)
        self.CFDSolver.setDVGeo(DVGeo)

        dv_keys = ["xdir", "ydir", "zdir"]

        grid_file = os.path.join(baseDir, "../../input_files/actuator_test_pipe.cgns")
        mesh = USMesh({"gridFile": grid_file})
        self.CFDSolver.setMesh(mesh)

        self.CFDSolver(self.ap)

        # check if solution failed
        self.assert_solution_failure()

        #############
        # TEST FWD AD
        #############

        # save these for the dot product tests
        resDot = {}

        for key in dv_keys:
            xDvDot = {key: 1}

            resDot[key] = self.CFDSolver.computeJacobianVectorProductFwd(
                xDvDot=xDvDot,
                # actuator changes only affect residuals
                residualDeriv=True,
            )

            self.handler.root_print("||dR/d%s||" % key)
            self.handler.par_add_norm("||dR/d%s||" % key, resDot[key], rtol=1e-12, atol=1e-12)

        #############
        # TEST BWD AD
        #############

        # we are only interested in checking the xDvBar result here
        dwBar = self.CFDSolver.getStatePerturbation(123)
        xDvBar = self.CFDSolver.computeJacobianVectorProductBwd(resBar=dwBar, xDvDeriv=True)

        for key in dv_keys:
            self.handler.root_print("||dR/d%s^T||" % key)
            self.handler.root_add_val("||dR/d%s^T||" % key, xDvBar[key.lower()], rtol=1e-12, atol=1e-12)

        ###############
        # TEST DOT PROD
        ###############

        for key in dv_keys:
            # this product is already the same on all procs because adflow handles comm for xDvBar
            xDvBar_tmp = xDvBar[key.lower()]
            first = np.dot(xDvBar_tmp, np.ones(xDvBar_tmp.shape[1]))
            # we need to reduce the resDot dot dwBar ourselves
            secondLocal = np.dot(resDot[key], dwBar)
            second = self.CFDSolver.comm.allreduce(secondLocal, op=MPI.SUM)

            # compare the final products
            np.testing.assert_allclose(first, second, atol=1e-10)


class ActuatorCmplxTests(reg_test_classes.CmplxRegTest):
    """
    Complex step tests for the actuator zone.
    """

    N_PROCS = 2
    ref_file = "actuator_tests.json"
    h = 1e-40

    def setUp(self):
        super().setUp()

        self.options = {
            "gridfile": os.path.join(baseDir, "../../input_files/actuator_test_pipe.cgns"),
            # the restart file was ran with thrust = 600 N and heat = 1e5 W
            # "restartfile": os.path.join(baseDir, "../../input_files/actuator_test_pipe.cgns"),
            "writevolumesolution": False,
            "writesurfacesolution": False,
            "writetecplotsurfacesolution": False,
            "mgcycle": "sg",
            "ncycles": 1000,
            "useanksolver": True,
            "usenksolver": True,
            "ankswitchtol": 10.0,
            "anksecondordswitchtol": 1e-2,
            "ankinnerpreconits": 1,
            "monitorvariables": ["cpu", "resrho", "resrhoe"],
            "volumevariables": ["temp", "mach", "resrho"],
            "surfacevariables": ["temp", "vx", "vy", "vz", "p", "ptloss", "mach", "rho"],
            "equationType": "Euler",
            "l2convergence": 1e-13,
            "adjointl2convergence": 1e-13,
        }

        options = copy.copy(adflowDefOpts)
        options["outputdirectory"] = os.path.join(baseDir, options["outputdirectory"])
        options.update(self.options)

        # CFDSolver = ADFLOW(options=options)
        CFDSolver = ADFLOW_C(options=options)

        CFDSolver.addFunction("mdot", "inlet", name="mdot_in")
        CFDSolver.addFunction("mdot", "outlet", name="mdot_out")

        CFDSolver.addFunction("aavgptot", "outlet", name="aavgptot_out")
        CFDSolver.addFunction("aavgptot", "inlet", name="aavgptot_in")

        CFDSolver.addFunction("mavgttot", "outlet", name="mavgttot_out")
        CFDSolver.addFunction("mavgttot", "inlet", name="mavgttot_in")

        CFDSolver.addFunction("aavgps", "outlet", name="aavgps_out")
        CFDSolver.addFunction("aavgps", "inlet", name="aavgps_in")

        CFDSolver.addFunction("area", "inlet", name="area_in")
        CFDSolver.addFunction("area", "outlet", name="area_out")

        CFDSolver.addFunction("mavgvx", "inlet", name="mavgvx_in")
        CFDSolver.addFunction("mavgvx", "outlet", name="mavgvx_out")

        # we just test mavgvi on the outlet plane for derivatives
        CFDSolver.addFunction("mavgvi", "outlet", name="mavgvi_out")

        CFDSolver.addFunction("forcexpressure", "inlet", name="forcexpressure_in")
        CFDSolver.addFunction("forcexpressure", "outlet", name="forcexpressure_out")

        CFDSolver.addFunction("forcexmomentum", "inlet", name="forcexmomentum_in")
        CFDSolver.addFunction("forcexmomentum", "outlet", name="forcexmomentum_out")

        self.CFDSolver = CFDSolver

        # this is imported from reg_aeroproblems utility script
        self.ap = ap_actuator_pipe

        actuatorFile = os.path.join(baseDir, "../../input_files/actuator_test_disk.xyz")
        self.CFDSolver.addActuatorRegion(
            actuatorFile,
            np.array([0, 0, 0]),
            np.array([1, 0, 0]),
            "actuator_region",
            # we will set these individually in the tests below
            thrust=0.0,
            torque=0.0,
            heat=0.0,
        )

        # add thrust and heat as AP DVs
        self.ap.setBCVar("Thrust", 0.0, "actuator_region")
        self.ap.addDV("Thrust", family="actuator_region", units="N", name="thrust")

        self.ap.setBCVar("Heat", 0.0, "actuator_region")
        self.ap.addDV("Heat", family="actuator_region", units="J/s", name="heat")

        # also add flowpower as an AZ function
        CFDSolver.addFunction("flowpower", "actuator_region", name="flowpower_az")

    def cmplx_test_actuator_adjoint(self):
        """Tests if the adjoint sensitivities are correct for the AZ DVs"""

        # define user functions
        my_force_functions = [
            "mdot_in",
            "mdot_out",
            "mavgvx_in",
            "mavgvx_out",
            "area_in",
            "area_out",
            "aavgps_in",
            "aavgps_out",
        ]
        cfd_force_functions = [
            "forcexpressure_in",
            "forcexpressure_out",
            "forcexmomentum_in",
            "forcexmomentum_out",
        ]
        my_power_functions = [
            "mdot_in",
            "mdot_out",
            "mavgttot_in",
            "mavgttot_out",
        ]

        def f_my_force(funcs):
            mdot_i = funcs["mdot_in"]
            mdot_o = -funcs["mdot_out"]

            vx_i = funcs["mavgvx_in"]
            vx_o = funcs["mavgvx_out"]

            area_i = funcs["area_in"]
            area_o = funcs["area_out"]

            aavgps_i = funcs["aavgps_in"]
            aavgps_o = funcs["aavgps_out"]

            funcs["my_force"] = mdot_o * vx_o + aavgps_o * area_o - (mdot_i * vx_i + aavgps_i * area_i)
            return funcs

        def f_cfd_force(funcs):
            fp_i = funcs["forcexpressure_in"]
            fp_o = funcs["forcexpressure_out"]

            fm_i = funcs["forcexmomentum_in"]
            fm_o = funcs["forcexmomentum_out"]

            funcs["cfd_force"] = fp_o + fm_o + fp_i + fm_i
            return funcs

        def f_my_power(funcs):
            mdot_i = funcs["mdot_in"]
            mdot_o = -funcs["mdot_out"]

            ttot_i = funcs["mavgttot_in"]
            ttot_o = funcs["mavgttot_out"]

            funcs["my_power"] = 1004.5 * (mdot_o * ttot_o - mdot_i * ttot_i)
            return funcs

        self.CFDSolver.addUserFunction("my_force", my_force_functions, f_my_force)
        self.CFDSolver.addUserFunction("cfd_force", cfd_force_functions, f_cfd_force)
        self.CFDSolver.addUserFunction("my_power", my_power_functions, f_my_power)

        # set the az force
        az_force = 0.0
        az_heat = 1e5
        aDV = {"thrust": az_force, "heat": az_heat}
        self.ap.setDesignVars(aDV)

        self.CFDSolver(self.ap)

        # check if solution failed
        self.assert_solution_failure()

        funcs = {}
        funcsSensCS = {}
        self.CFDSolver.evalFunctions(self.ap, funcs, evalFuncs=["my_force", "cfd_force", "my_power", "mavgvi_out"])

        funcs_plus = {}
        for dv in ["thrust", "heat"]:
            # save the old dv
            dvsave = aDV[dv]

            # perturb
            aDV[dv] += self.h * 1j
            self.ap.setDesignVars(aDV)

            # call solver again
            # we can also not re-set the flow and call the solver a few times until complex parts converge
            self.CFDSolver.resetFlow(self.ap)
            self.CFDSolver(self.ap)

            # check if solution failed
            self.assert_solution_failure()

            # save the new funcs in a dict
            funcs_plus[dv] = {}

            # eval functions
            self.CFDSolver.evalFunctions(
                self.ap, funcs_plus[dv], evalFuncs=["my_force", "cfd_force", "my_power", "mavgvi_out"]
            )

            # compute the sens
            funcsSensCS[dv] = {}
            for f in ["my_force", "cfd_force", "my_power", "mavgvi_out"]:
                fname = "actuator_pipe_" + f
                funcsSensCS[dv][f] = np.imag(funcs_plus[dv][fname]) / self.h

            # reset the DV
            aDV[dv] = dvsave

        ##################
        # TEST DERIVATIVES
        ##################

        # here we compare the CS derivatives to the adjoint values computed by the real test
        # we treat the CS value as the truth, so if this test passes,
        # we assume the adjoint sensitivities are also true

        # my force

        # thrust
        ref_val = self.handler.db["my_force sens"]["thrust"]
        np.testing.assert_allclose(funcsSensCS["thrust"]["my_force"], ref_val, atol=1e-10, rtol=1e-10)

        # heat
        ref_val = self.handler.db["my_force sens"]["heat"]
        np.testing.assert_allclose(funcsSensCS["heat"]["my_force"], ref_val, atol=1e-10, rtol=1e-10)

        # cfd force

        # thrust
        ref_val = self.handler.db["cfd_force sens"]["thrust"]
        np.testing.assert_allclose(funcsSensCS["thrust"]["cfd_force"], ref_val, atol=1e-10, rtol=1e-10)

        # heat
        ref_val = self.handler.db["cfd_force sens"]["heat"]
        np.testing.assert_allclose(funcsSensCS["heat"]["cfd_force"], ref_val, atol=1e-10, rtol=1e-10)

        # my power

        # thrust
        ref_val = self.handler.db["my_power sens"]["thrust"]
        np.testing.assert_allclose(funcsSensCS["thrust"]["my_power"], ref_val, atol=1e-10, rtol=1e-10)

        # heat
        ref_val = self.handler.db["my_power sens"]["heat"]
        np.testing.assert_allclose(funcsSensCS["heat"]["my_power"], ref_val, atol=1e-10, rtol=1e-10)

        # mavgvi
        # thrust
        ref_val = self.handler.db["mavgvi sens"]["thrust"]
        np.testing.assert_allclose(funcsSensCS["thrust"]["mavgvi_out"], ref_val, atol=1e-10, rtol=1e-10)

        # heat
        ref_val = self.handler.db["mavgvi sens"]["heat"]
        np.testing.assert_allclose(funcsSensCS["heat"]["mavgvi_out"], ref_val, atol=1e-10, rtol=1e-10)

    def cmplx_test_actuator_flowpower_adjoint(self):
        """We test this adjoint separately because we need to have a finite thrust for this to actually test"""

        # set the az force
        az_force = 600.0
        az_heat = 1e5
        aDV = {"thrust": az_force, "heat": az_heat}
        self.ap.setDesignVars(aDV)

        # We dont need to rerun, restart file has the correct state. just run a residual
        self.CFDSolver(self.ap)

        # check if solution failed
        self.assert_solution_failure()

        funcs = {}
        funcsSensCS = {}
        self.CFDSolver.evalFunctions(self.ap, funcs, evalFuncs=["flowpower_az"])

        funcs_plus = {}
        for dv in ["thrust", "heat"]:
            # save the old dv
            dvsave = aDV[dv]

            # perturb
            aDV[dv] += self.h * 1j
            self.ap.setDesignVars(aDV)

            # call solver again
            # we can also not re-set the flow and call the solver a few times until complex parts converge
            self.CFDSolver.resetFlow(self.ap)
            self.CFDSolver(self.ap)

            # check if solution failed
            self.assert_solution_failure()

            # save the new funcs in a dict
            funcs_plus[dv] = {}

            # eval functions
            self.CFDSolver.evalFunctions(self.ap, funcs_plus[dv], evalFuncs=["flowpower_az"])

            # compute the sens
            funcsSensCS[dv] = np.imag(funcs_plus[dv]["actuator_pipe_flowpower_az"]) / self.h

            # reset the DV
            aDV[dv] = dvsave

        ##################
        # TEST DERIVATIVES
        ##################

        # here we compare the CS derivatives to the adjoint values computed by the real test
        # we treat the CS value as the truth, so if this test passes,
        # we assume the adjoint sensitivities are also true

        # thrust
        ref_val = self.handler.db["flowpower sens"]["thrust"]
        np.testing.assert_allclose(funcsSensCS["thrust"], ref_val, atol=1e-10, rtol=1e-10)

        # heat
        ref_val = self.handler.db["flowpower sens"]["heat"]
        np.testing.assert_allclose(funcsSensCS["heat"], ref_val, atol=1e-10, rtol=1e-10)


# Cp of the nozzle gas: gamma * R / (gamma - 1) with the R of ap_actuator_overset
CP_OVERSET = 1.4 * 287.87 / 0.4

# The overset conic nozzle, and the same nozzle as a 1-to-1 multiblock mesh
NOZZLE_OVERSET_GRID = os.path.join(baseDir, "../../input_files/conic_conv_nozzle.cgns")
NOZZLE_MB_GRID = os.path.join(baseDir, "../../input_files/conic_conv_nozzle_mb.cgns")

# The actuator zone for the overset tests is a thin slab across the whole nozzle,
# normal to the flow direction (y). On the overset mesh it crosses the band where
# the nozzle's O-grid and its core block both have compute cells.
OVERSET_AZ_LOWER = [-0.2, 0.04, -0.2]
OVERSET_AZ_UPPER = [0.2, 0.06, 0.2]


def writeBoxSurface(fileName, lower, upper):
    """
    Write the closed surface of the axis-aligned box [lower, upper] as a
    multiblock plot3d file, one 2x2 block per face, with the normals pointing
    outward as addActuatorRegion requires.
    """
    faces = []
    for axis in range(3):
        # e_a x e_b = e_axis, so (a, b) orders the upper face outward and (b, a)
        # the lower face
        a, b = (axis + 1) % 3, (axis + 2) % 3
        for value, (u, v) in ((upper[axis], (a, b)), (lower[axis], (b, a))):
            face = np.zeros((2, 2, 3))
            for j in range(2):
                for i in range(2):
                    face[j, i, axis] = value
                    face[j, i, u] = (lower[u], upper[u])[i]
                    face[j, i, v] = (lower[v], upper[v])[j]
            faces.append(face)

    with open(fileName, "w") as f:
        f.write("%d\n" % len(faces))
        for _ in faces:
            f.write("2 2 1\n")
        for face in faces:
            for dim in range(3):
                for j in range(2):
                    for i in range(2):
                        f.write("%.16g\n" % face[j, i, dim])


def energyRise(funcs, prefix=""):
    """Total enthalpy rise of the nozzle flow from inlet to outlet, in W"""
    # negate mdot out because of the normal, mdot in is already positive
    mdot_i = funcs[prefix + "mdot_in"]
    mdot_o = -funcs[prefix + "mdot_out"]

    ttot_i = funcs[prefix + "mavgttot_in"]
    ttot_o = funcs[prefix + "mavgttot_out"]

    return CP_OVERSET * (mdot_o * ttot_o - mdot_i * ttot_i)


def setupNozzleActuator(solverClass, gridFile, options):
    """
    Set up the conic nozzle with the actuator zone of the overset tests. Returns the
    solver, the aero problem and the temporary directory that holds the actuator
    surface file.
    """
    comm = MPI.COMM_WORLD

    allOptions = copy.copy(adflowDefOpts)
    allOptions["outputdirectory"] = os.path.join(baseDir, allOptions["outputdirectory"])
    allOptions.update(
        {
            "gridfile": gridFile,
            # the grid files hold the nozzle flow without the actuator zone
            "restartfile": gridFile,
            "writevolumesolution": False,
            "writesurfacesolution": False,
            "writetecplotsurfacesolution": False,
            "equationType": "Euler",
            "flowtype": "internal",
            "mgcycle": "sg",
            "ncycles": 2000,
            "useanksolver": True,
            "usenksolver": True,
            "anksecondordswitchtol": 1e-2,
            "nkswitchtol": 1e-4,
            "monitorvariables": ["cpu", "resrho", "resrhoe"],
            "l2convergence": 1e-13,
            "adjointl2convergence": 1e-13,
            "nearwalldist": 0.001,
            "blocksplitting": True,
            "zipperSurfaceFamily": "zipper_fam",
        }
    )
    allOptions.update(options)

    CFDSolver = solverClass(options=allOptions)

    CFDSolver.addFamilyGroup("zipper_fam", ["inlet", "outlet", "allWalls"])

    CFDSolver.addFunction("mdot", "inlet", name="mdot_in")
    CFDSolver.addFunction("mdot", "outlet", name="mdot_out")

    CFDSolver.addFunction("mavgttot", "inlet", name="mavgttot_in")
    CFDSolver.addFunction("mavgttot", "outlet", name="mavgttot_out")

    # the actuator surface is written by the root proc into a temporary directory
    tmpDir = None
    if comm.rank == 0:
        tmpDir = tempfile.mkdtemp()
        writeBoxSurface(os.path.join(tmpDir, "az.xyz"), OVERSET_AZ_LOWER, OVERSET_AZ_UPPER)
    tmpDir = comm.bcast(tmpDir, root=0)

    CFDSolver.addActuatorRegion(
        os.path.join(tmpDir, "az.xyz"),
        np.array([0.0, 0.0, 0.0]),
        np.array([0.0, 1.0, 0.0]),
        "actuator_region",
        # we will set these individually in the tests below
        thrust=0.0,
        torque=0.0,
        heat=0.0,
    )
    CFDSolver.addFunction("flowpower", "actuator_region", name="flowpower_az")

    # the energy balance as a user function, so that we can get its derivatives
    def f_my_power(funcs):
        funcs["my_power"] = energyRise(funcs)
        return funcs

    CFDSolver.addUserFunction("my_power", ["mdot_in", "mdot_out", "mavgttot_in", "mavgttot_out"], f_my_power)

    ap = copy.deepcopy(ap_actuator_overset)
    ap.setBCVar("Pressure", 79326.7, "outlet")
    ap.setBCVar("PressureStagnation", 100000.0, "inlet")
    ap.setBCVar("TemperatureStagnation", 500.0, "inlet")

    # add thrust and heat as AP DVs
    ap.setBCVar("Thrust", 0.0, "actuator_region")
    ap.addDV("Thrust", family="actuator_region", units="N", name="thrust")

    ap.setBCVar("Heat", 0.0, "actuator_region")
    ap.addDV("Heat", family="actuator_region", units="J/s", name="heat")

    return CFDSolver, ap, tmpDir


def removeTmpDir(comm, tmpDir):
    comm.barrier()
    if comm.rank == 0:
        shutil.rmtree(tmpDir)


def solveMultiblockNozzle(dvs):
    """
    Solve the multiblock nozzle, which has no overlap, with the same actuator zone and
    design variables, and return the functions
    """
    CFDSolver, ap, tmpDir = setupNozzleActuator(ADFLOW, NOZZLE_MB_GRID, {})
    try:
        ap.setDesignVars(dvs)
        CFDSolver(ap)

        funcs = {}
        CFDSolver.checkSolutionFailure(ap, funcs)
        if funcs["fail"]:
            raise RuntimeError("the multiblock nozzle did not converge")

        CFDSolver.evalFunctions(ap, funcs)
    finally:
        removeTmpDir(CFDSolver.comm, tmpDir)

    return funcs


class ActuatorOversetTests(reg_test_classes.RegTest):
    """
    Tests for an actuator zone on an overset mesh. The zone crosses the band where
    two overset meshes both have compute cells, so the heat and thrust must be
    spread over that volume counted once for the flow to receive all of them.

    The inlet and outlet mass flows of this nozzle only agree to about 1%, which is
    too coarse to check the heat with the energy balance alone. Instead, the energy
    balance and the flow power are compared with the same actuator zone on the
    multiblock version of the nozzle, which has no overlap.
    """

    N_PROCS = 2
    ref_file = "actuator_overset_tests.json"

    def setUp(self):
        super().setUp()
        self.CFDSolver, self.ap, self.tmpDir = setupNozzleActuator(ADFLOW, NOZZLE_OVERSET_GRID, {})

    def tearDown(self):
        removeTmpDir(self.CFDSolver.comm, self.tmpDir)
        super().tearDown()

    def test_overset_thrust_and_heat(self):
        """Tests if the flow receives the same heat and power as on the mesh without overlap"""

        dvs = {"thrust": 200.0, "heat": 1e5}
        # need to set all dvs because training may re-use leftover dvs from a previous test
        self.ap.setDesignVars(dvs)

        self.CFDSolver(self.ap)

        # check if solution failed
        self.assert_solution_failure()

        funcs = {}
        self.CFDSolver.evalFunctions(self.ap, funcs)

        #################
        # TEST STATE NORM
        #################
        utils.assert_states_allclose(self.handler, self.CFDSolver)

        ################
        # TEST ALL FUNCS
        ################
        self.handler.root_print("all functionals")
        self.handler.root_add_dict("all functionals", funcs, rtol=1e-12, atol=1e-12)

        mbFuncs = solveMultiblockNozzle(dvs)

        # the energy that reaches the flow, which is short by the heat and work of
        # the overlap if the overlap is counted twice
        np.testing.assert_allclose(
            energyRise(funcs, prefix=self.ap.name + "_"), energyRise(mbFuncs, prefix=self.ap.name + "_"), rtol=5e-3
        )

        # the power integrated over the zone must count the overlap once as well
        flowpower = self.ap.name + "_flowpower_az"
        np.testing.assert_allclose(funcs[flowpower], mbFuncs[flowpower], rtol=5e-3)

    def test_overset_adjoint(self):
        """Tests the adjoint sensitivities of the energy balance and the flow power"""

        az_force = 200.0
        az_heat = 1e5
        self.ap.setDesignVars({"thrust": az_force, "heat": az_heat})

        self.CFDSolver(self.ap)

        # check if solution failed
        self.assert_solution_failure()

        funcs = {}
        funcsSens = {}
        self.CFDSolver.evalFunctions(self.ap, funcs, evalFuncs=["my_power", "flowpower_az"])
        self.CFDSolver.evalFunctionsSens(self.ap, funcsSens, evalFuncs=["my_power", "flowpower_az"])

        # check if adjoint failed
        self.assert_adjoint_failure()

        my_power_sens = funcsSens[self.ap.name + "_my_power"]
        flowpower_sens = funcsSens[self.ap.name + "_flowpower_az"]

        # test values with the ref file, the complex step test checks them
        self.handler.root_print("my_power sens")
        self.handler.root_add_dict("my_power sens", my_power_sens, rtol=1e-12, atol=1e-12)

        self.handler.root_print("flowpower sens")
        self.handler.root_add_dict("flowpower sens", flowpower_sens, rtol=1e-12, atol=1e-12)

    def test_overset_partials(self):
        """Dot product tests for the actuator DVs and the volume coordinates"""

        az_force = 200.0
        az_heat = 1e5
        self.ap.setDesignVars({"thrust": az_force, "heat": az_heat})

        self.CFDSolver(self.ap)

        # check if solution failed
        self.assert_solution_failure()

        dwBar = self.CFDSolver.getStatePerturbation(123)

        ##############
        # ACTUATOR DVS
        ##############

        resDot = {}
        for DV in self.ap.DVs.values():
            # regular aero DVs do not need the family name, but the BC names do require the fam names
            xDvDot = {DV.key + "_actuator_region": 1}
            resDot[DV.key] = self.CFDSolver.computeJacobianVectorProductFwd(xDvDot=xDvDot, residualDeriv=True)

            self.handler.root_print("||dR/d%s||" % DV.key)
            self.handler.par_add_norm("||dR/d%s||" % DV.key, resDot[DV.key], rtol=1e-12, atol=1e-12)

        xDvBar = self.CFDSolver.computeJacobianVectorProductBwd(resBar=dwBar, xDvDerivAero=True)

        for DV in self.ap.DVs.values():
            self.handler.root_print("||dR/d%s^T||" % DV.key)
            self.handler.root_add_val("||dR/d%s^T||" % DV.key, xDvBar[DV.key.lower()], rtol=1e-12, atol=1e-12)

            # this product is already the same on all procs because adflow handles comm for xDvBar
            first = np.dot(xDvBar[DV.key.lower()], 1.0)
            # we need to reduce the resDot dot dwBar ourselves
            second = self.CFDSolver.comm.allreduce(np.dot(resDot[DV.key], dwBar), op=MPI.SUM)
            np.testing.assert_allclose(first, second, rtol=1e-12)

        ####################
        # VOLUME COORDINATES
        ####################

        # the zone volume, and so the source terms, depend on the volume coordinates
        xVDot = self.CFDSolver.getSpatialPerturbation(314)
        resDotXv = self.CFDSolver.computeJacobianVectorProductFwd(xVDot=xVDot, residualDeriv=True)
        xVBar = self.CFDSolver.computeJacobianVectorProductBwd(resBar=dwBar, xVDeriv=True)

        self.handler.root_print("||dR/dXv||")
        self.handler.par_add_norm("||dR/dXv||", resDotXv, rtol=1e-12, atol=1e-12)

        first = self.CFDSolver.comm.allreduce(np.dot(xVDot, xVBar), op=MPI.SUM)
        second = self.CFDSolver.comm.allreduce(np.dot(resDotXv, dwBar), op=MPI.SUM)
        np.testing.assert_allclose(first, second, rtol=1e-10)


class ActuatorOversetCmplxTests(reg_test_classes.CmplxRegTest):
    """
    Complex step tests for the actuator zone on an overset mesh.
    """

    N_PROCS = 2
    ref_file = "actuator_overset_tests.json"
    h = 1e-40

    def setUp(self):
        super().setUp()
        self.CFDSolver, self.ap, self.tmpDir = setupNozzleActuator(
            ADFLOW_C, NOZZLE_OVERSET_GRID, {"ankswitchtol": 10.0, "ankinnerpreconits": 1}
        )

    def tearDown(self):
        removeTmpDir(self.CFDSolver.comm, self.tmpDir)
        super().tearDown()

    def cmplx_test_overset_adjoint(self):
        """Compares complex step derivatives with the adjoint values from the real test"""

        # Only the thrust is perturbed, since the complex solve is expensive. Its
        # derivatives go through both the source terms and the power integral.
        self.ap.setDesignVars({"thrust": 200.0 + self.h * 1j, "heat": 1e5})

        self.CFDSolver(self.ap)

        # check if solution failed
        self.assert_solution_failure()

        funcs = {}
        self.CFDSolver.evalFunctions(self.ap, funcs, evalFuncs=["my_power", "flowpower_az"])

        ##################
        # TEST DERIVATIVES
        ##################

        # here we compare the CS derivatives to the adjoint values computed by the real test
        # we treat the CS value as the truth, so if this test passes,
        # we assume the adjoint sensitivities are also true
        for f, ref in [("my_power", "my_power sens"), ("flowpower_az", "flowpower sens")]:
            sensCS = np.imag(funcs[self.ap.name + "_" + f]) / self.h
            np.testing.assert_allclose(sensCS, self.handler.db[ref]["thrust"], atol=1e-10, rtol=1e-10)


if __name__ == "__main__":
    unittest.main()
