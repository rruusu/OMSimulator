-- status: correct
-- teardown_command: rm -rf BouncingBall-lua/
-- linux: yes
-- ucrt64: yes
-- win: yes
-- mac: yes
-- asan: yes

oms_setCommandLineOption("--suppressPath=true")
oms_setTempDirectory("./BouncingBall-lua/")
oms_setWorkingDirectory("./BouncingBall-lua/")

oms_newModel("model")
oms_addSystem("model.root", oms_system_wc)

oms_addSubModel("model.root.BouncingBall", "../../resources/BouncingBall.fmu")

oms_setResultFile("model", "BouncingBall-cs.mat")
oms_setStopTime("model", 3.0)
oms_setTolerance("model.root", 1e-5, 1e-5)

oms_instantiate("model")
oms_initialize("model")
oms_simulate("model")
oms_terminate("model")
oms_delete("model")

if 1 == oms_compareSimulationResults("../../references/BouncingBall-cs.mat", "BouncingBall-cs.mat", "model.root.BouncingBall.h", 1e-4, 1e-4) then
  print("signal h is equal")
else
  print("signal h is not equal")
end

oms_newModel("model")
oms_addSystem("model.root", oms_system_sc)

oms_addSubModel("model.root.BouncingBall", "../../resources/BouncingBall.fmu")

oms_setResultFile("model", "BouncingBall-me-cvode.mat")
oms_setStopTime("model", 3.0)
oms_setTolerance("model.root", 1e-7, 1e-7)
oms_setVariableStepSize("model.root", 0.1, 1e-6, 1.0)
oms_setLoggingInterval("model", 0.001)

oms_instantiate("model")
oms_initialize("model")
oms_simulate("model")
oms_terminate("model")
oms_delete("model")

if 1 == oms_compareSimulationResults("../../references/BouncingBall-me.mat", "BouncingBall-me-cvode.mat", "model.root.BouncingBall.h", 1e-4, 1e-4) then
  print("signal h is equal")
else
  print("signal h is not equal")
end

oms_setCommandLineOption("--solver=arkode")

oms_newModel("model")
oms_addSystem("model.root", oms_system_sc)

oms_addSubModel("model.root.BouncingBall", "../../resources/BouncingBall.fmu")

oms_setResultFile("model", "BouncingBall-me-arkode.mat")
oms_setStopTime("model", 3.0)
oms_setTolerance("model.root", 1e-7, 1e-7)
oms_setVariableStepSize("model.root", 0.1, 1e-6, 1.0)
oms_setLoggingInterval("model", 0.001)

oms_instantiate("model")
oms_initialize("model")
oms_simulate("model")
oms_terminate("model")
oms_delete("model")

if 1 == oms_compareSimulationResults("../../references/BouncingBall-me.mat", "BouncingBall-me-arkode.mat", "model.root.BouncingBall.h", 1e-4, 1e-4) then
  print("signal h is equal")
else
  print("signal h is not equal")
end

-- Result:
-- info:    Result file: BouncingBall-cs.mat (bufferSize=1)
-- signal h is equal
-- info:    maximum step size for 'model.root': 1.000000
-- info:    Result file: BouncingBall-me-cvode.mat (bufferSize=1)
-- info:    Final Statistics for 'model.root':
--          NumSteps = 2 NumRhsEvals  = 3 NumLinSolvSetups = 2
--          NumNonlinSolvIters = 2 NumNonlinSolvConvFails = 0 NumErrTestFails = 0
-- signal h is equal
-- info:    maximum step size for 'model.root': 1.000000
-- info:    Result file: BouncingBall-me-arkode.mat (bufferSize=1)
-- info:    Final Statistics for 'model.root':
--          NumSteps = 2 NumRhsEvals  = 21 NumLinSolvSetups = 2
--          NumNonlinSolvIters = 10 NumNonlinSolvConvFails = 0 NumErrTestFails = 0
-- signal h is equal
-- endResult
