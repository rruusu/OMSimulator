/*
 * This file is part of OpenModelica.
 *
 * Copyright (c) 1998-CurrentYear, Open Source Modelica Consortium (OSMC),
 * c/o Linköpings universitet, Department of Computer and Information Science,
 * SE-58183 Linköping, Sweden.
 *
 * All rights reserved.
 *
 * THIS PROGRAM IS PROVIDED UNDER THE TERMS OF GPL VERSION 3 LICENSE OR
 * THIS OSMC PUBLIC LICENSE (OSMC-PL) VERSION 1.2.
 * ANY USE, REPRODUCTION OR DISTRIBUTION OF THIS PROGRAM CONSTITUTES
 * RECIPIENT'S ACCEPTANCE OF THE OSMC PUBLIC LICENSE OR THE GPL VERSION 3,
 * ACCORDING TO RECIPIENTS CHOICE.
 *
 * The OpenModelica software and the Open Source Modelica
 * Consortium (OSMC) Public License (OSMC-PL) are obtained
 * from OSMC, either from the above address,
 * from the URLs: http://www.ida.liu.se/projects/OpenModelica or
 * http://www.openmodelica.org, and in the OpenModelica distribution.
 * GNU version 3 is obtained from: http://www.gnu.org/copyleft/gpl.html.
 *
 * This program is distributed WITHOUT ANY WARRANTY; without
 * even the implied warranty of MERCHANTABILITY or FITNESS
 * FOR A PARTICULAR PURPOSE, EXCEPT AS EXPRESSLY SET FORTH
 * IN THE BY RECIPIENT SELECTED SUBSIDIARY LICENSE CONDITIONS OF OSMC-PL.
 *
 * See the full OSMC Public License conditions for more details.
 *
 */

#include "SystemSC.h"

#include "Component.h"
#include "ComponentFMUME.h"
#include "ComponentTable.h"
#include "Flags.h"
#include "Model.h"
#include "ssd/Tags.h"

#include <algorithm>
#include <cstring>
#include <sstream>
#include <cmath>

int oms::cvode_rhs(realtype t, N_Vector y, N_Vector ydot, void* user_data)
{
  static const double U = sqrt(DBL_EPSILON);

  SystemSC* system = (SystemSC*)user_data;
  oms_status_enu_t status;
  fmi2Status fmistatus;

  // smallest step made by the difference quotient Jacobian evaluation
  double sigmaMin = 0.0;
  double fnorm = 0.0;

  double h = 0.0;
  CVodeGetCurrentStep(system->solverData.cvode.mem, &h);

  size_t maxStates = system->nStates.empty() ? 0 : *std::max_element(system->nStates.begin(), system->nStates.end());
  std::unique_ptr<double> vs(new double[maxStates]);
  double* values = vs.get();

  // update states in FMUs
  size_t j = 0;
  for (size_t i=0; i < system->fmus.size(); ++i)
  {
    system->fmus[i]->setTime(t);

    if (0 == system->nStates[i])
      continue;

    for (size_t k = 0; k < system->nStates[i]; k++, j++) {
      values[k] = NV_Ith_S(y, j);

      double w = NV_Ith_S(system->solverData.cvode.ewt, j);
      double f = system->states_der[i][k] * w;
      fnorm += f * f;

      // smallest possible difference quotient step size used by CVODE
      double s = 1.0 / w;
      if (sigmaMin == 0.0 || s < sigmaMin)
        sigmaMin = s;
    }

    // set states
    status = system->fmus[i]->setContinuousStates(values);
    if (oms_status_ok != status) return status;
  }

  if (fnorm > 0.0 && h > 0.0)
    sigmaMin *= 1000.0 * DBL_EPSILON * h * j * sqrt(fnorm);

  system->restoreInputs(system->simulationGraph, system->initial_guess);

  // Solve loops to a sufficient precision for Jacobian calculation
  system->updateInputs(system->simulationGraph, 8 * sigmaMin);

  // get state derivatives
  for (size_t j=0, k=0; j < system->fmus.size(); ++j)
  {
    if (0 == system->nStates[j])
      continue;

    // get state derivatives
    status = system->fmus[j]->getDerivatives(values);
    if (oms_status_ok != status) return status;

    for (size_t i=0; i < system->nStates[j]; ++i, ++k)
      NV_Ith_S(ydot, k) = values[i];
  }

  return 0;
}

int oms::cvode_roots(realtype t, N_Vector y, realtype *gout, void *user_data)
{
  logDebug("cvode_roots at time " + std::to_string(t));
  SystemSC* system = (SystemSC*)user_data;
  oms_status_enu_t status;
  fmi2Status fmistatus;

  // update states in FMUs
  for (size_t i=0, j=0; i < system->fmus.size(); ++i)
  {
    system->fmus[i]->setTime(t);

    if (0 == system->nStates[i])
      continue;

    for (size_t k = 0; k < system->nStates[i]; k++, j++)
      system->states[i][k] = NV_Ith_S(y, j);

    // set states
    status = system->fmus[i]->setContinuousStates(system->states[i]);
    if (oms_status_ok != status) return status;
  }

  system->restoreInputs(system->simulationGraph, system->initial_guess);

  system->updateInputs(system->simulationGraph);

  for (size_t i = 0, j=0; i < system->fmus.size(); ++i)
  {
    fmistatus = fmi2_getEventIndicators(system->fmus[i]->getFMU(), system->event_indicators[i], system->nEventIndicators[i]);
    if (fmi2OK != fmistatus) logError_FMUCall("fmi2_getEventIndicators", system->fmus[i]);

    for (size_t k=0; k < system->nEventIndicators[i]; k++, j++)
      gout[j] = system->event_indicators[i][k];
  }

  return 0;
}


oms::SystemSC::SystemSC(const ComRef& cref, Model* parentModel, System* parentSystem)
  : oms::System(cref, oms_system_sc, parentModel, parentSystem, oms::Flags::Solver())
{
}

oms::SystemSC::~SystemSC()
{
}

oms::System* oms::SystemSC::NewSystem(const oms::ComRef& cref, oms::Model* parentModel, oms::System* parentSystem)
{
  if (!cref.isValidIdent())
  {
    logError_InvalidIdent(cref);
    return NULL;
  }

  if ((parentModel && parentSystem) || (!parentModel && !parentSystem))
  {
    logError_InternalError;
    return NULL;
  }

  System* system = new SystemSC(cref, parentModel, parentSystem);
  return system;
}

std::string oms::SystemSC::getSolverName() const
{
  switch (solverMethod)
  {
    case oms_solver_sc_explicit_euler:
      return std::string("euler");
    case oms_solver_sc_cvode:
      return std::string("cvode");
    case oms_solver_sc_arkode:
      return std::string("arkode");
    default:
      return std::string("unknown");
  }
}

oms_status_enu_t oms::SystemSC::setSolverMethod(std::string solver)
{
  if (std::string("euler") == solver)
    solverMethod = oms_solver_sc_explicit_euler;
  else if (std::string("cvode") == solver)
    solverMethod = oms_solver_sc_cvode;
  else if (std::string("arkode") == solver)
    solverMethod = oms_solver_sc_arkode;
  else
    return oms_status_error;

  return oms_status_ok;
}

oms_status_enu_t oms::SystemSC::exportToSSD_SimulationInformation(pugi::xml_node& node) const
{
  std::ostringstream ssAbsoluteTolerance, ssRelativeTolerance, ssMinimumStepSize, ssMaximumStepSize, ssInitialStepSize;
  ssAbsoluteTolerance << absoluteTolerance;
  ssRelativeTolerance << relativeTolerance;
  ssMinimumStepSize << minimumStepSize;
  ssMaximumStepSize << maximumStepSize;
  ssInitialStepSize << initialStepSize;

  /* ssd:SimulationInformation should be added as vendor specific annotations from Version 1.0 */
  pugi::xml_node node_simulation_information = node.append_child(oms::ssp::Version1_0::simulation_information);

  pugi::xml_node node_solver = node_simulation_information.append_child(oms::ssp::Version1_0::VariableStepSolver);
  node_solver.append_attribute("description") = getSolverName().c_str();
  node_solver.append_attribute("absoluteTolerance") = ssAbsoluteTolerance.str().c_str();
  node_solver.append_attribute("relativeTolerance") = ssRelativeTolerance.str().c_str();
  node_solver.append_attribute("minimumStepSize") = ssMinimumStepSize.str().c_str();
  node_solver.append_attribute("maximumStepSize") = ssMaximumStepSize.str().c_str();
  node_solver.append_attribute("initialStepSize") = ssInitialStepSize.str().c_str();

  return oms_status_ok;
}

oms_status_enu_t oms::SystemSC::importFromSSD_SimulationInformation(const pugi::xml_node& node, const std::string& sspVersion)
{
  std::string solverName = "";
  const char* VariableStepSolver = "";

  pugi::xml_node variableStepSolver = node.child(oms::ssp::Version1_0::VariableStepSolver);
  if (variableStepSolver)
  {
    solverName = variableStepSolver.attribute("description").as_string();
    VariableStepSolver = oms::ssp::Version1_0::VariableStepSolver;
  }
  else
  {
    solverName = node.child("VariableStepSolver").attribute("description").as_string();
    VariableStepSolver = "VariableStepSolver";
  }

  if (oms_status_ok != setSolverMethod(solverName))
    return oms_status_error;

  absoluteTolerance = node.child(VariableStepSolver).attribute("absoluteTolerance").as_double();
  relativeTolerance = node.child(VariableStepSolver).attribute("relativeTolerance").as_double();
  minimumStepSize = node.child(VariableStepSolver).attribute("minimumStepSize").as_double();
  maximumStepSize = node.child(VariableStepSolver).attribute("maximumStepSize").as_double();
  initialStepSize = node.child(VariableStepSolver).attribute("initialStepSize").as_double();
  return oms_status_ok;
}

oms_status_enu_t oms::SystemSC::instantiate()
{
  time = getModel().getStartTime();

  // there shouldn't be any subsystem
  for (const auto& subsystem : getSubSystems())
    if (oms_status_ok != subsystem.second->instantiate())
      return oms_status_error;

  size_t n_states = 0;
  for (const auto& component : getComponents())
  {
    if (oms_status_ok != component.second->instantiate())
      return oms_status_error;

    if (component.second->getType() == oms_component_fmu)
    {
      fmus.push_back(dynamic_cast<ComponentFMUME*>(component.second));

      callEventUpdate.push_back(fmi2False);
      terminateSimulation.push_back(fmi2False);
      nStates.push_back(fmus.back()->getNumberOfContinuousStates());
      n_states += nStates.back();
      nEventIndicators.push_back(fmus.back()->getNumberOfEventIndicators());

      states.push_back((double*)calloc(nStates.back(), sizeof(double)));
      states_der.push_back((double*)calloc(nStates.back(), sizeof(double)));
      states_nominal.push_back((double*)calloc(nStates.back(), sizeof(double)));
      event_indicators.push_back((double*)calloc(nEventIndicators.back(), sizeof(double)));
      event_indicators_prev.push_back((double*)calloc(nEventIndicators.back(), sizeof(double)));
    }
  }

  if (n_states == 0)
  {
    solverMethod = oms_solver_sc_explicit_euler;
    logInfo("model doesn't contain any continuous state");
  }

  if (oms_solver_sc_explicit_euler == solverMethod)
    ;
  else if (oms_solver_sc_cvode == solverMethod || oms_solver_sc_arkode == solverMethod)
    solverData.cvode.mem = NULL;
  else
    return logError_InternalError;

  return oms_status_ok;
}

oms_status_enu_t oms::SystemSC::initialize()
{
  clock.reset();
  CallClock callClock(clock);

  if (oms_status_ok != updateDependencyGraphs())
    return oms_status_error;

  if (oms_status_ok != updateInputs(initializationGraph))
    return oms_status_error;

  for (const auto& subsystem : getSubSystems())
    if (oms_status_ok != subsystem.second->initialize())
      return oms_status_error;

  for (const auto& component : getComponents())
    if (oms_status_ok != component.second->initialize())
      return oms_status_error;

  oms_status_enu_t status;
  size_t n_event_indicators = 0;
  for (size_t i=0; i<fmus.size(); ++i)
  {
    // get states and state derivatives
    if (fmus[i]->getNumberOfContinuousStates() > 0)
    {
      status = fmus[i]->getContinuousStates(states[i]);
      if (oms_status_ok != status) return status;
      status = fmus[i]->getDerivatives(states_der[i]);
      if (oms_status_ok != status) return status;
      status = fmus[i]->getNominalsOfContinuousStates(states_nominal[i]);
      if (oms_status_ok != status) return status;

      // Check if nominals are greater 0
      bool illegalNominals = false;
      for(size_t l=0; l<nStates[i]; l++)
      {
        if (states_nominal[i][l] <= 0)
        {
          if (Flags::ZeroNominal())
          {
            if (!illegalNominals)
              logWarning(std::string(fmus[i]->getFullCref()) + ": Illegal nominal value will be replaced with 1.0 because the flag --zeroNominal is used");
            illegalNominals = true;
            states_nominal[i][l] = 1.0;
          }
          else
            return logError(std::string(fmus[i]->getFullCref()) + ": Illegal nominal value provided by the FMU.");
        }
      }
    }
    n_event_indicators += nEventIndicators[i];
    if (fmus[i]->getNumberOfEventIndicators() > 0)
    {
      status = fmus[i]->getEventindicators(event_indicators[i]);
      if (oms_status_ok != status) return status;
    }
  }

  if (oms_solver_sc_cvode == solverMethod)
  {
    size_t n_states = 0;
    for (size_t i=0; i < fmus.size(); ++i)
      n_states += nStates[i];

    solverData.cvode.y = N_VNew_Serial(static_cast<long>(n_states));
    if (!solverData.cvode.y) logError("SUNDIALS_ERROR: N_VNew_Serial() failed - returned NULL pointer");
    for (size_t j=0, k=0; j < fmus.size(); ++j)
      for (size_t i=0; i < nStates[j]; ++i, ++k)
        NV_Ith_S(solverData.cvode.y, k) = states[j][i];
    //N_VPrint_Serial(solverData.cvode.y);

    solverData.cvode.abstol = N_VNew_Serial(static_cast<long>(n_states));
    if (!solverData.cvode.abstol) logError("SUNDIALS_ERROR: N_VNew_Serial() failed - returned NULL pointer");
    solverData.cvode.ewt = N_VNew_Serial(static_cast<long>(n_states));
    if (!solverData.cvode.ewt) logError("SUNDIALS_ERROR: N_VClone() failed - returned NULL pointer");
    for (size_t j=0, k=0; j < fmus.size(); ++j) {
      for (size_t i=0; i < nStates[j]; ++i, ++k) {
        double abstol = absoluteTolerance * states_nominal[j][i];
        NV_Ith_S(solverData.cvode.abstol, k) = abstol;
        NV_Ith_S(solverData.cvode.ewt, k) = 1.0 / (relativeTolerance * fabs(states[j][i]) + abstol);
      }
    }
    //N_VPrint_Serial(solverData.cvode.abstol);

    // Call CVodeCreate to create the solver memory and specify the
    // Backward Differentiation Formula and the use of a Newton iteration
    solverData.cvode.mem = CVodeCreate(CV_BDF);
    if (!solverData.cvode.mem) logError("SUNDIALS_ERROR: CVodeCreate() failed - returned NULL pointer");

    int flag = CVodeSetUserData(solverData.cvode.mem, (void*)this);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeSetUserData() failed with flag = " + std::to_string(flag));

    // Call CVodeInit to initialize the integrator memory and specify the
    // user's right hand side function in y'=cvode_rhs(t,y), the inital time T0, and
    // the initial dependent variable vector y.
    flag = CVodeInit(solverData.cvode.mem, cvode_rhs, time, solverData.cvode.y);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeInit() failed with flag = " + std::to_string(flag));

    flag = CVodeRootInit(solverData.cvode.mem, n_event_indicators, cvode_roots);
    if (flag != CV_SUCCESS) logError("SUNDIALS_ERROR: CVodeRootInit() failed with flag = " + std::to_string(flag));

    // Call CVodeSVtolerances to specify the scalar relative tolerance
    // and vector absolute tolerances
    flag = CVodeSVtolerances(solverData.cvode.mem, relativeTolerance, solverData.cvode.abstol);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeSVtolerances() failed with flag = " + std::to_string(flag));

    // Call N_VNew_Serial and SUNDenseMatrix to generate dense vector abd natrix for lin. solver module
    solverData.cvode.liny = N_VNew_Serial(n_states);
    if (solverData.cvode.liny == NULL) logError("SUNDIALS_ERROR: N_VNew_Serial() failed");
    solverData.cvode.J = SUNDenseMatrix(n_states, n_states);
    if (solverData.cvode.J == NULL) logError("SUNDIALS_ERROR: N_VNew_Serial() failed");

    // Call SUNLinSol_Dense to creat linear solver object
    solverData.cvode.linSol = SUNLinSol_Dense(solverData.cvode.liny, solverData.cvode.J);
    if (solverData.cvode.linSol == NULL) logError("SUNDIALS_ERROR: SUNLinSol_Dense() failed");

    // Call CVodeSetLinearSolver to set the dense linear solver */
    flag = CVodeSetLinearSolver(solverData.cvode.mem, solverData.cvode.linSol, solverData.cvode.J);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeSetLinearSolver() failed with flag = " + std::to_string(flag));

    logInfo("maximum step size for '" + std::string(getFullCref()) + "': " + std::to_string(maximumStepSize));
    flag = CVodeSetMaxStep(solverData.cvode.mem, maximumStepSize);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeSetMaxStep() failed with flag = " + std::to_string(flag));

    // further settings from cpp runtime
    flag = CVodeSetInitStep(solverData.cvode.mem, initialStepSize);                      // INITIAL STEPSIZE
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeSetInitStep() failed with flag = " + std::to_string(flag));
    flag = CVodeSetMaxOrd(solverData.cvode.mem, Flags::CVODEMaxOrder());                 // MAXIMUM ORDER
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeSetMaxOrd() failed with flag = " + std::to_string(flag));
    flag = CVodeSetMaxConvFails(solverData.cvode.mem, Flags::CVODEMaxNLSFailures());     // MAXIMUM NUMBER OF NONLINEAR CONVERGENCE FAILURES
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeSetMaxConvFails() failed with flag = " + std::to_string(flag));
    flag = CVodeSetStabLimDet(solverData.cvode.mem, true);                               // STABILITY DETECTION
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeSetStabLimDet() failed with flag = " + std::to_string(flag));
    flag = CVodeSetMinStep(solverData.cvode.mem, minimumStepSize);                       // MINIMUM STEPSIZE
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeSetMinStep() failed with flag = " + std::to_string(flag));
    flag = CVodeSetMaxNonlinIters(solverData.cvode.mem, Flags::CVODEMaxNLSIterations()); // MAXIMUM NUMBER OF ITERATIONS
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeSetMaxNonlinIters() failed with flag = " + std::to_string(flag));
    flag = CVodeSetMaxErrTestFails(solverData.cvode.mem, Flags::CVODEMaxErrTestFails()); // MAXIMUM NUMBER OF ERROR TEST FAILURES
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeSetMaxErrTestFails() failed with flag = " + std::to_string(flag));
    flag = CVodeSetMaxNumSteps(solverData.cvode.mem, Flags::CVODEMaxSteps());            // MAXIMUM NUMBER OF STEPS
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeSetMaxNumSteps() failed with flag = " + std::to_string(flag));
  }
  else if (oms_solver_sc_arkode == solverMethod) // You need to add this enum value
  {
    // 1. Initialize Vectors (Same as CVODE)
    size_t n_states = 0;
    for (size_t i=0; i < fmus.size(); ++i)
      n_states += nStates[i];

    solverData.cvode.y = N_VNew_Serial(static_cast<long>(n_states));
    if (!solverData.cvode.y) logError("SUNDIALS_ERROR: N_VNew_Serial() failed - returned NULL pointer");
    for (size_t j=0, k=0; j < fmus.size(); ++j)
      for (size_t i=0; i < nStates[j]; ++i, ++k)
        NV_Ith_S(solverData.cvode.y, k) = states[j][i];
    //N_VPrint_Serial(solverData.cvode.y);

    solverData.cvode.abstol = N_VNew_Serial(static_cast<long>(n_states));
    if (!solverData.cvode.abstol) logError("SUNDIALS_ERROR: N_VNew_Serial() failed - returned NULL pointer");
    solverData.cvode.ewt = N_VNew_Serial(static_cast<long>(n_states));
    if (!solverData.cvode.ewt) logError("SUNDIALS_ERROR: N_VClone() failed - returned NULL pointer");
    for (size_t j=0, k=0; j < fmus.size(); ++j) {
      for (size_t i=0; i < nStates[j]; ++i, ++k) {
        double abstol = absoluteTolerance * states_nominal[j][i];
        NV_Ith_S(solverData.cvode.abstol, k) = abstol;
        NV_Ith_S(solverData.cvode.ewt, k) = 1.0 / (relativeTolerance * fabs(states[j][i]) + abstol);
      }
    }

    // 2. Create Solver Memory
    // We pass NULL for the explicit function (fe) and cvode_rhs for the implicit function (fi)
    // This sets up a Diagonally Implicit Runge-Kutta (DIRK) method, suitable for stiff circuits.
    solverData.cvode.mem = ARKStepCreate(NULL, cvode_rhs, time, solverData.cvode.y);
    if (!solverData.cvode.mem) logError("SUNDIALS_ERROR: ARKStepCreate() failed");

    // 3. Set User Data
    int flag = ARKStepSetUserData(solverData.cvode.mem, (void*)this);

    // 4. Set Tolerances
    flag = ARKStepSVtolerances(solverData.cvode.mem, relativeTolerance, solverData.cvode.abstol);

    // 5. Set Linear Solver (Essential for Stiff/Implicit problems)
    solverData.cvode.liny = N_VNew_Serial(n_states);
    solverData.cvode.J = SUNDenseMatrix(n_states, n_states);
    solverData.cvode.linSol = SUNLinSol_Dense(solverData.cvode.liny, solverData.cvode.J);
    
    flag = ARKStepSetLinearSolver(solverData.cvode.mem, solverData.cvode.linSol, solverData.cvode.J);

    // 6. Max Step Size
    logInfo("maximum step size for '" + std::string(getFullCref()) + "': " + std::to_string(maximumStepSize));
    flag = ARKStepSetMaxStep(solverData.cvode.mem, maximumStepSize);
    if (flag < 0) logError("SUNDIALS_ERROR: ARKStepSetMaxStep() failed with flag = " + std::to_string(flag));

    flag = ARKStepSetInitStep(solverData.cvode.mem, initialStepSize);                      // INITIAL STEPSIZE
    if (flag < 0) logError("SUNDIALS_ERROR: ARKStepSetInitStep() failed with flag = " + std::to_string(flag));
    flag = ARKStepSetMaxConvFails(solverData.cvode.mem, Flags::CVODEMaxNLSFailures());     // MAXIMUM NUMBER OF NONLINEAR CONVERGENCE FAILURES
    if (flag < 0) logError("SUNDIALS_ERROR: ARKStepSetMaxConvFails() failed with flag = " + std::to_string(flag));
    flag = ARKStepSetMinStep(solverData.cvode.mem, minimumStepSize);                       // MINIMUM STEPSIZE
    if (flag < 0) logError("SUNDIALS_ERROR: ARKStepSetMinStep() failed with flag = " + std::to_string(flag));
    flag = ARKStepSetMaxNonlinIters(solverData.cvode.mem, Flags::CVODEMaxNLSIterations()); // MAXIMUM NUMBER OF ITERATIONS
    if (flag < 0) logError("SUNDIALS_ERROR: ARKStepSetMaxNonlinIters() failed with flag = " + std::to_string(flag));
    flag = ARKStepSetMaxErrTestFails(solverData.cvode.mem, Flags::CVODEMaxErrTestFails()); // MAXIMUM NUMBER OF ERROR TEST FAILURES
    if (flag < 0) logError("SUNDIALS_ERROR: ARKStepSetMaxErrTestFails() failed with flag = " + std::to_string(flag));
    flag = ARKStepSetMaxNumSteps(solverData.cvode.mem, Flags::CVODEMaxSteps());            // MAXIMUM NUMBER OF STEPS
    if (flag < 0) logError("SUNDIALS_ERROR: ARKStepSetMaxNumSteps() failed with flag = " + std::to_string(flag));
    
    // 7. Root Finding (Optional, if you still use roots)
    flag = ARKStepRootInit(solverData.cvode.mem, n_event_indicators, cvode_roots);
  }

  // Mark algebraic loops to be updated on next call
  forceLoopsToBeUpdated();

  return oms_status_ok;
}

oms_status_enu_t oms::SystemSC::terminate()
{
  for (const auto& subsystem : getSubSystems())
    if (oms_status_ok != subsystem.second->terminate())
      return oms_status_error;

  for (const auto& component : getComponents())
    if (oms_status_ok != component.second->terminate())
      return oms_status_error;

  if (oms_solver_sc_cvode == solverMethod && solverData.cvode.mem)
  {
    long int nst, nfe, nsetups, nni, ncfn, netf;
    int flag;

    flag = CVodeGetNumSteps(solverData.cvode.mem, &nst);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeGetNumSteps() failed with flag = " + std::to_string(flag));
    flag = CVodeGetNumRhsEvals(solverData.cvode.mem, &nfe);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeGetNumRhsEvals() failed with flag = " + std::to_string(flag));
    flag = CVodeGetNumLinSolvSetups(solverData.cvode.mem, &nsetups);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeGetNumLinSolvSetups() failed with flag = " + std::to_string(flag));
    flag = CVodeGetNumErrTestFails(solverData.cvode.mem, &netf);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeGetNumErrTestFails() failed with flag = " + std::to_string(flag));
    flag = CVodeGetNumNonlinSolvIters(solverData.cvode.mem, &nni);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeGetNumNonlinSolvIters() failed with flag = " + std::to_string(flag));
    flag = CVodeGetNumNonlinSolvConvFails(solverData.cvode.mem, &ncfn);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeGetNumNonlinSolvConvFails() failed with flag = " + std::to_string(flag));

    std::string msg = "Final Statistics for '" + std::string(getFullCref()) + "':\n";
    msg += "NumSteps = " + std::to_string(nst) + " NumRhsEvals  = " + std::to_string(nfe) + " NumLinSolvSetups = " + std::to_string(nsetups) + "\n";
    msg += "NumNonlinSolvIters = " + std::to_string(nni) + " NumNonlinSolvConvFails = " + std::to_string(ncfn) + " NumErrTestFails = " + std::to_string(netf);
    logInfo(msg);

    SUNMatDestroy(solverData.cvode.J);
    N_VDestroy_Serial(solverData.cvode.liny);
    SUNLinSolFree(solverData.cvode.linSol);
    N_VDestroy_Serial(solverData.cvode.y);
    N_VDestroy_Serial(solverData.cvode.abstol);
    N_VDestroy_Serial(solverData.cvode.ewt);
    CVodeFree(&(solverData.cvode.mem));
    solverData.cvode.mem = NULL;
  }
  else if (oms_solver_sc_arkode == solverMethod && solverData.cvode.mem)
  {
    long int nst, nfe, nsetups, nni, ncfn, netf, dummy;
    int flag;

    flag = ARKStepGetNumSteps(solverData.cvode.mem, &nst);
    if (flag < 0) logError("SUNDIALS_ERROR: ARKStepGetNumSteps() failed with flag = " + std::to_string(flag));
    flag = ARKStepGetNumRhsEvals(solverData.cvode.mem, &dummy, &nfe);
    if (flag < 0) logError("SUNDIALS_ERROR: ARKodGetNumRhsEvals() failed with flag = " + std::to_string(flag));
    flag = ARKStepGetNumLinSolvSetups(solverData.cvode.mem, &nsetups);
    if (flag < 0) logError("SUNDIALS_ERROR: ARKodGetNumLinSolvSetups() failed with flag = " + std::to_string(flag));
    flag = ARKStepGetNumErrTestFails(solverData.cvode.mem, &netf);
    if (flag < 0) logError("SUNDIALS_ERROR: ARKodGetNumErrTestFails() failed with flag = " + std::to_string(flag));
    flag = ARKStepGetNumNonlinSolvIters(solverData.cvode.mem, &nni);
    if (flag < 0) logError("SUNDIALS_ERROR: ARKodGetNumNonlinSolvIters() failed with flag = " + std::to_string(flag));
    flag = ARKStepGetNumNonlinSolvConvFails(solverData.cvode.mem, &ncfn);
    if (flag < 0) logError("SUNDIALS_ERROR: ARKodGetNumNonlinSolvConvFails() failed with flag = " + std::to_string(flag));

    std::string msg = "Final Statistics for '" + std::string(getFullCref()) + "':\n";
    msg += "NumSteps = " + std::to_string(nst) + " NumRhsEvals  = " + std::to_string(nfe) + " NumLinSolvSetups = " + std::to_string(nsetups) + "\n";
    msg += "NumNonlinSolvIters = " + std::to_string(nni) + " NumNonlinSolvConvFails = " + std::to_string(ncfn) + " NumErrTestFails = " + std::to_string(netf);
    logInfo(msg);

    SUNMatDestroy(solverData.cvode.J);
    N_VDestroy_Serial(solverData.cvode.liny);
    SUNLinSolFree(solverData.cvode.linSol);
    N_VDestroy_Serial(solverData.cvode.y);
    N_VDestroy_Serial(solverData.cvode.abstol);
    N_VDestroy_Serial(solverData.cvode.ewt);
    ARKStepFree(&(solverData.cvode.mem));
    solverData.cvode.mem = NULL;
  }

  for (size_t i=0; i<fmus.size(); ++i)
  {
    free(states[i]);
    free(states_der[i]);
    free(states_nominal[i]);
    free(event_indicators[i]);
    free(event_indicators_prev[i]);
  }

  fmus.clear();
  callEventUpdate.clear();
  terminateSimulation.clear();
  nStates.clear();
  nEventIndicators.clear();
  states.clear();
  states_der.clear();
  states_nominal.clear();
  event_indicators.clear();
  event_indicators_prev.clear();

  return oms_status_ok;
}

oms_status_enu_t oms::SystemSC::reset()
{
  for (const auto& subsystem : getSubSystems())
    if (oms_status_ok != subsystem.second->reset())
      return oms_status_error;

  for (const auto& component : getComponents())
    if (oms_status_ok != component.second->reset())
      return oms_status_error;

  time = getModel().getStartTime();

  if (oms_solver_sc_cvode == solverMethod && solverData.cvode.mem)
  {
    long int nst, nfe, nsetups, nni, ncfn, netf;
    int flag;

    flag = CVodeGetNumSteps(solverData.cvode.mem, &nst);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeGetNumSteps() failed with flag = " + std::to_string(flag));
    flag = CVodeGetNumRhsEvals(solverData.cvode.mem, &nfe);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeGetNumRhsEvals() failed with flag = " + std::to_string(flag));
    flag = CVodeGetNumLinSolvSetups(solverData.cvode.mem, &nsetups);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeGetNumLinSolvSetups() failed with flag = " + std::to_string(flag));
    flag = CVodeGetNumErrTestFails(solverData.cvode.mem, &netf);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeGetNumErrTestFails() failed with flag = " + std::to_string(flag));
    flag = CVodeGetNumNonlinSolvIters(solverData.cvode.mem, &nni);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeGetNumNonlinSolvIters() failed with flag = " + std::to_string(flag));
    flag = CVodeGetNumNonlinSolvConvFails(solverData.cvode.mem, &ncfn);
    if (flag < 0) logError("SUNDIALS_ERROR: CVodeGetNumNonlinSolvConvFails() failed with flag = " + std::to_string(flag));

    std::string msg = "Final Statistics for '" + std::string(getFullCref()) + "':\n";
    msg += "NumSteps = " + std::to_string(nst) + " NumRhsEvals  = " + std::to_string(nfe) + " NumLinSolvSetups = " + std::to_string(nsetups) + "\n";
    msg += "NumNonlinSolvIters = " + std::to_string(nni) + " NumNonlinSolvConvFails = " + std::to_string(ncfn) + " NumErrTestFails = " + std::to_string(netf);
    logInfo(msg);

    SUNMatDestroy(solverData.cvode.J);
    N_VDestroy_Serial(solverData.cvode.liny);
    SUNLinSolFree(solverData.cvode.linSol);
    N_VDestroy_Serial(solverData.cvode.y);
    N_VDestroy_Serial(solverData.cvode.abstol);
    CVodeFree(&(solverData.cvode.mem));
    solverData.cvode.mem = NULL;
  }
  else if (oms_solver_sc_arkode == solverMethod && solverData.cvode.mem)
  {
    long int nst, nfe, nsetups, nni, ncfn, netf, dummy;
    int flag;

    flag = ARKStepGetNumSteps(solverData.cvode.mem, &nst);
    if (flag < 0) logError("SUNDIALS_ERROR: ARKStepGetNumSteps() failed with flag = " + std::to_string(flag));
    flag = ARKStepGetNumRhsEvals(solverData.cvode.mem, &dummy, &nfe);
    if (flag < 0) logError("SUNDIALS_ERROR: ARKodGetNumRhsEvals() failed with flag = " + std::to_string(flag));
    flag = ARKStepGetNumLinSolvSetups(solverData.cvode.mem, &nsetups);
    if (flag < 0) logError("SUNDIALS_ERROR: ARKodGetNumLinSolvSetups() failed with flag = " + std::to_string(flag));
    flag = ARKStepGetNumErrTestFails(solverData.cvode.mem, &netf);
    if (flag < 0) logError("SUNDIALS_ERROR: ARKodGetNumErrTestFails() failed with flag = " + std::to_string(flag));
    flag = ARKStepGetNumNonlinSolvIters(solverData.cvode.mem, &nni);
    if (flag < 0) logError("SUNDIALS_ERROR: ARKodGetNumNonlinSolvIters() failed with flag = " + std::to_string(flag));
    flag = ARKStepGetNumNonlinSolvConvFails(solverData.cvode.mem, &ncfn);
    if (flag < 0) logError("SUNDIALS_ERROR: ARKodGetNumNonlinSolvConvFails() failed with flag = " + std::to_string(flag));

    std::string msg = "Final Statistics for '" + std::string(getFullCref()) + "':\n";
    msg += "NumSteps = " + std::to_string(nst) + " NumRhsEvals  = " + std::to_string(nfe) + " NumLinSolvSetups = " + std::to_string(nsetups) + "\n";
    msg += "NumNonlinSolvIters = " + std::to_string(nni) + " NumNonlinSolvConvFails = " + std::to_string(ncfn) + " NumErrTestFails = " + std::to_string(netf);
    logInfo(msg);

    SUNMatDestroy(solverData.cvode.J);
    N_VDestroy_Serial(solverData.cvode.liny);
    SUNLinSolFree(solverData.cvode.linSol);
    N_VDestroy_Serial(solverData.cvode.y);
    N_VDestroy_Serial(solverData.cvode.abstol);
    N_VDestroy_Serial(solverData.cvode.ewt);
    ARKStepFree(&(solverData.cvode.mem));
    solverData.cvode.mem = NULL;
  }

  return oms_status_ok;
}

oms_status_enu_t oms::SystemSC::doStep()
{
  switch(solverMethod)
  {
    case oms_solver_sc_explicit_euler:
      return doStepEuler(time + maximumStepSize);

    case oms_solver_sc_cvode:
    case oms_solver_sc_arkode:
      return doStepCVODE(time + maximumStepSize);

    default:
      return logError_InternalError;
  }
}

oms_status_enu_t oms::SystemSC::doStepEuler(double stopTime)
{
  fmi2Status fmistatus;
  oms_status_enu_t status;

  // Step 1: Initialize state variables and time
  const fmi2Real end_time = std::min(time + maximumStepSize, stopTime);
  const fmi2Real event_time_tolerance = 1e-4;

  logDebug("doStepEuler: " + std::to_string(time) + " -> " + std::to_string(end_time));

  // Step 2: Backup states for potential rollback
  std::vector<double *> states_backup;
  std::vector<double *> states_der_backup;

  for (size_t i = 0; i < fmus.size(); ++i)
  {
    if (nStates[i] > 0)
    {
      states_backup.push_back((double*)calloc(nStates[i], sizeof(double)));
      states_der_backup.push_back((double*)calloc(nStates[i], sizeof(double)));
    }
    else
    {
      states_backup.push_back(nullptr);
      states_der_backup.push_back(nullptr);
    }
  }
  for (size_t i = 0; i < fmus.size(); ++i)
  {
    if (nStates[i] > 0)
    {
      status = fmus[i]->getContinuousStates(states_backup[i]);
      if (oms_status_ok != status) return status;
      status = fmus[i]->getDerivatives(states_der_backup[i]);
      if (oms_status_ok != status) return status;
    }
    fmistatus = fmi2_getEventIndicators(fmus[i]->getFMU(), event_indicators_prev[i], nEventIndicators[i]);
    if (fmi2OK != fmistatus) logError_FMUCall("fmi2_getEventIndicators", fmus[i]);
  }

  fmi2Real step_size_adjustment = maximumStepSize;
  fmi2Real event_time = end_time;
  bool event_detected = false;

  fmi2Real tnext = end_time + 1.0;
  bool terminated = false;
  for (size_t i = 0; i < fmus.size(); ++i)
  {
    if (fmus[i]->getEventInfo()->nextEventTimeDefined && (tnext > fmus[i]->getEventInfo()->nextEventTime) && (time < fmus[i]->getEventInfo()->nextEventTime))
      tnext = fmus[i]->getEventInfo()->nextEventTime;

    if(fmus[i]->getEventInfo()->terminateSimulation)
    {
      logInfo("Simulation terminated by FMU " + std::string(fmus[i]->getFullCref()) + " at time " + std::to_string(time));
      getModel().setStopTime(time);
      terminated = true;
    }
  }

  saveInputs(simulationGraph, initial_guess);

  // Step 3: Main integration loop
  while (time < end_time && !terminated)
  {
    if(tnext < event_time)
      event_time = tnext;

    step_size_adjustment *= 0.5; // reduce the step size in each iteration

    // TODO: Check callEventUpdate values!

    // a. Evaluate states at time 'event_time' for each FMU
    // set time
    for (const auto& component : getComponents())
      component.second->setTime(event_time);
      
    const fmi2Real step_size = event_time - time;  // Substep size, do one step from current time to the event
    logDebug("step_size: " + std::to_string(step_size) + " | " + std::to_string(time) + " -> " + std::to_string(event_time));
    for (size_t i = 0; i < fmus.size(); ++i)
    {
      if (0 == nStates[i])
        continue;

      for (size_t k = 0; k < nStates[i]; ++k)
        states[i][k] = states_backup[i][k] + step_size * states_der_backup[i][k];

      status = fmus[i]->setContinuousStates(states[i]);
      if (oms_status_ok != status) return status;
    }

    updateInputs(simulationGraph);

    // b. Event Detection
    event_detected = event_time == tnext;
    logDebug("Event detected: " + std::to_string(event_detected));
    for (size_t i = 0; i < fmus.size() && !event_detected; ++i)
    {
      fmistatus = fmi2_getEventIndicators(fmus[i]->getFMU(), event_indicators[i], nEventIndicators[i]);
      if (fmi2OK != fmistatus) logError_FMUCall("fmi2_getEventIndicators", fmus[i]);

      for (size_t k=0; k < nEventIndicators[i]; k++)
      {
        if ((event_indicators[i][k] > 0) != (event_indicators_prev[i][k] > 0))
        {
          logDebug("event detected");
          event_detected = true;
          break;
        }
      }
    }

    // c. Event handling and step advancement
    if (!event_detected)
    {
      logDebug("no event detected");

      if (event_time == end_time)
      {
        // Integrate normally to the end time if no events are ahead
        time = event_time;
        step_size_adjustment = maximumStepSize;

        // FMUs are already at time 'event_time'
        // for (const auto& component : getComponents())
        //   component.second->setTime(time);

        // emit the left limit of the event (if it hasn't already been emitted)
        // We already did an input update earlier
        // updateInputs(simulationGraph); //pass the continuousTimeMode dependency graph which involves only connections of type Real
        if (isTopLevelSystem())
          getModel().emit(time, false);
          
        for (size_t i = 0; i < fmus.size(); ++i)
        {
          fmistatus = fmi2_completedIntegratorStep(fmus[i]->getFMU(), fmi2True, &callEventUpdate[i], &terminateSimulation[i]);
          if (fmi2OK != fmistatus) return logError_FMUCall("fmi2_completedIntegratorStep", fmus[i]);

          if(terminateSimulation[i])
          {
            logInfo("Simulation terminated by FMU " + std::string(fmus[i]->getFullCref()) + " at time " + std::to_string(time));
            getModel().setStopTime(time);
            terminated = true;
          }
        }

        // Save new initial guesses for algebraic loops
        saveInputs(simulationGraph, initial_guess);

        logDebug("integrate normally to the end time if no events are ahead");
      }
      else
      {
        // Advance to the tentative event time and check again
        event_time += step_size_adjustment;
        logDebug("advance to the tentative event time and check again");
        
        // Put algebraic loop inputs back to the values at the last finished time step
        restoreInputs(simulationGraph, initial_guess);
      }
    }
    else
    {
      if (event_time == tnext || step_size_adjustment < event_time_tolerance)
      {
        logDebug("event found!!! " + std::to_string(event_time));

        // Event detected: Restore to last "safe" state and integrate directly to event time
        time = event_time;
        step_size_adjustment = maximumStepSize;
        event_time = end_time;

        // FMUs are already at time 'event_time'
        // for (const auto& component : getComponents())
        //   component.second->setTime(time);

        // emit the left limit of the event (if it hasn't already been emitted)
        if (isTopLevelSystem())
          getModel().emit(time, false);

        // Enter event mode and handle discrete state updates for each FMU
        for (size_t i = 0; i < fmus.size(); ++i)
        {
          fmistatus = fmi2_completedIntegratorStep(fmus[i]->getFMU(), fmi2True, &callEventUpdate[i], &terminateSimulation[i]);
          if (fmi2OK != fmistatus) return logError_FMUCall("fmi2_completedIntegratorStep", fmus[i]);

          if(terminateSimulation[i])
          {
            logInfo("Simulation terminated by FMU " + std::string(fmus[i]->getFullCref()) + " at time " + std::to_string(time));
            getModel().setStopTime(time);
            terminated = true;
          }

          fmistatus = fmi2_enterEventMode(fmus[i]->getFMU());
          if (fmi2OK != fmistatus) logError_FMUCall("fmi2_enterEventMode", fmus[i]);

          fmus[i]->doEventIteration();
        }
        
        // Update all inputs, including non-continuous ones
        updateInputs(eventGraph);
        
        // emit the right limit of the event
        if (isTopLevelSystem())
          getModel().emit(time, true);
        
        // Go back to continuous time mode
        for (size_t i = 0; i < fmus.size(); ++i)
        {
          fmistatus = fmi2_enterContinuousTimeMode(fmus[i]->getFMU());
          if (fmi2OK != fmistatus) logError_FMUCall("fmi2_enterContinuousTimeMode", fmus[i]);
        }
        
        // Save new initial guesses for algebraic loops
        saveInputs(simulationGraph, initial_guess);
        
        for (size_t i = 0; i < fmus.size(); ++i)
        {
          if (nStates[i] > 0)
          {
            status = fmus[i]->getContinuousStates(states_backup[i]);
            if (oms_status_ok != status) return status;
            status = fmus[i]->getDerivatives(states_der_backup[i]);
            if (oms_status_ok != status) return status;
          }

          if (nEventIndicators[i] > 0)
          {
            status = fmus[i]->getEventindicators(event_indicators_prev[i]);
            if (oms_status_ok != status) return status;
          }
        }

        // find next time event
        tnext = end_time + 1.234;
        for (size_t i = 0; i < fmus.size(); ++i)
        {
          if (fmus[i]->getEventInfo()->nextEventTimeDefined && (tnext > fmus[i]->getEventInfo()->nextEventTime) && (time < fmus[i]->getEventInfo()->nextEventTime))
            tnext = fmus[i]->getEventInfo()->nextEventTime;

          if(fmus[i]->getEventInfo()->terminateSimulation)
          {
            logInfo("Simulation terminated by FMU " + std::string(fmus[i]->getFullCref()) + " at time " + std::to_string(time));
            getModel().setStopTime(time);
            terminated = true;
          }
        }
      }
      else
      {
        // Ok, event must be little earlier
        event_time -= step_size_adjustment;

        // Put algebraic loop inputs back to the values at the last finished time step
        restoreInputs(simulationGraph, initial_guess);
      }
    }
  }

  for (size_t i=0; i < fmus.size(); ++i)
  {
    if (nStates[i] > 0)
    {
      free(states_backup[i]);
      free(states_der_backup[i]);
    }
  }

  return oms_status_ok;
}

oms_status_enu_t oms::SystemSC::doStepCVODE(double stopTime)
{
  fmi2Status fmistatus;
  oms_status_enu_t status;
  int flag = 0;
  bool tnext_is_event = false;

  const fmi2Real end_time = stopTime;

  // find next time event
  fmi2Real tnext = end_time+1.0;
  for (size_t i = 0; i < fmus.size(); ++i)
  {
    if (fmus[i]->getEventInfo()->nextEventTimeDefined && (tnext > fmus[i]->getEventInfo()->nextEventTime))
      tnext = fmus[i]->getEventInfo()->nextEventTime;

    if(fmus[i]->getEventInfo()->terminateSimulation)
    {
      logInfo("Simulation terminated by FMU " + std::string(fmus[i]->getFullCref()) + " at time " + std::to_string(time));
      getModel().setStopTime(time);
      time = end_time;
    }
  }

  tnext_is_event = tnext <= end_time;
  tnext = std::min(tnext, end_time);

  logDebug("tnext: " + std::to_string(tnext));

  // Get the logging interval, defaulting to initial step size
  double loggingInterval = getModel().getLoggingInterval();
  if (loggingInterval == 0.0)
    loggingInterval = this->maximumStepSize;

  double tout = this->time + loggingInterval;

  logDebug("CVode: " + std::to_string(time) + " -> " + std::to_string(end_time));

  saveInputs(simulationGraph, initial_guess);

  for (size_t j=0, k=0; j < fmus.size(); ++j)
    for (size_t i=0; i < nStates[j]; ++i, ++k)
      NV_Ith_S(solverData.cvode.y, k) = states[j][i];

  // Advance integrator (to end of step or next root)
  bool is_interpolated = false;
  double cvode_time = time;
  if (solverMethod == oms_solver_sc_cvode)
  {
    // This will force the solver to take a step only to tnext
    // The 'tout' argument for CVode will integrate beyond it and return an interpolant
    CVodeSetStopTime(solverData.cvode.mem, tnext);

    flag = CVode(solverData.cvode.mem, tout, solverData.cvode.y, &cvode_time, CV_ONE_STEP);
    if (flag < 0)
      return logError("SUNDIALS_ERROR: CVode() failed with flag = " + std::to_string(flag));

    // CVode will return an interpolant for roots. In that case it should always be reset at the root.
    // Otherwise it will make use of rhs calculations made before the event.
    // This will cause it to ignore any changes in the rhs from current time to cv_mem->cv_tn.
    is_interpolated = flag == (solverMethod == oms_solver_sc_arkode ? ARK_ROOT_RETURN : CV_ROOT_RETURN);

    // Sanity check, should not be triggered.
    // To avoid resorting to this, CV_NORMAL is used above when tnext is too close.
    if (cvode_time > tnext)
    {
      logWarning("SystemSC::doStepCVODE: Stopping time overstepped by CVODE");

      // This fails to do the necessary interpolation when the previous call has stopped at a root.
      // flag = CVode(solverData.cvode.mem, tnext, solverData.cvode.y, &cvode_time, CV_NORMAL);
      // if (flag < 0)
      //   return logError("SUNDIALS_ERROR: CVode() failed with flag = " + std::to_string(flag));

      // Issue with the approach below:
      // - Internal time of CVODE stays at previously returned value.
      // - This may cause it to skip a root.

      // Interpolate states to value at tnext
      int retval = CVodeGetDky(solverData.cvode.mem, tnext, 0, solverData.cvode.y);
      if (retval != CV_SUCCESS)
        return logError("SUNDIALS_ERROR: CVodeGetDky() failed with flag = " + std::to_string(retval));

      flag = CV_TSTOP_RETURN;
      cvode_time = tnext;
    }

    CVodeGetErrWeights(solverData.cvode.mem, solverData.cvode.ewt);
  }
  else if (solverMethod == oms_solver_sc_arkode)
  {
    // This will force the solver to take a step only to tnext
    // The 'tout' argument for CVode will integrate beyond it and return an interpolant
    ARKStepSetStopTime(solverData.cvode.mem, tnext);

    flag = ARKStepEvolve(solverData.cvode.mem, tout, solverData.cvode.y, &cvode_time, ARK_ONE_STEP);
    if (flag < 0)
      return logError("SUNDIALS_ERROR: ARKStepEvolve() failed with flag = " + std::to_string(flag));

    // ARKode will return an interpolant for roots. In that case it should always be reset at the root.
    // Otherwise it will make use of rhs calculations made before the event.
    // This will cause it to ignore any changes in the rhs from current time to cv_mem->cv_tn.
    is_interpolated = flag == ARK_ROOT_RETURN;

    ARKStepGetErrWeights(solverData.cvode.mem, solverData.cvode.ewt);
  }

  restoreInputs(simulationGraph, initial_guess);

  while (time < cvode_time)
  {
    time = std::min(time + loggingInterval, cvode_time);

    // Interpolate solutions at output intervals
    if (solverMethod == oms_solver_sc_cvode)
    {
      int retval = CVodeGetDky(solverData.cvode.mem, time, 0, solverData.cvode.y);
      if (retval != CV_SUCCESS)
        return logError("SUNDIALS_ERROR: CVodeGetDky() failed with flag = " + std::to_string(retval));
    }
    else if (solverMethod == oms_solver_sc_arkode)
    {
      int retval = ARKStepGetDky(solverData.cvode.mem, time, 0, solverData.cvode.y);
      if (retval != CV_SUCCESS)
        return logError("SUNDIALS_ERROR: ARKStepGetDky() failed with flag = " + std::to_string(retval));
    }

    // set time
    for (const auto& component : getComponents())
      component.second->setTime(time);

    for (size_t i = 0, j=0; i < fmus.size(); ++i)
    {
      if (nStates[i] == 0)
        continue;

      for (size_t k = 0; k < nStates[i]; k++, j++)
        states[i][k] = NV_Ith_S(solverData.cvode.y, j);

      // set states
      status = fmus[i]->setContinuousStates(states[i]);
      if (oms_status_ok != status) return status;
    }

    updateInputs(simulationGraph);
    if (isTopLevelSystem())
      getModel().emit(time, false);
  }

  bool immediateEvent = false;
  for (size_t i = 0; i < fmus.size(); ++i)
  {
    if (nStates[i] > 0)
    {
      status = fmus[i]->getDerivatives(states_der[i]);
      if (oms_status_ok != status) return status;
    }
    
    fmistatus = fmi2_completedIntegratorStep(fmus[i]->getFMU(), fmi2True, &callEventUpdate[i], &terminateSimulation[i]);
    if (fmi2OK != fmistatus) return logError_FMUCall("fmi2_completedIntegratorStep", fmus[i]);

    if (terminateSimulation[i])
    {
      logInfo("Simulation terminated by FMU " + std::string(fmus[i]->getFullCref()) + " at time " + std::to_string(time));
      getModel().setStopTime(time);
    }

    immediateEvent = immediateEvent || callEventUpdate[i];
  }

  if (flag == CV_ROOT_RETURN || tnext_is_event && time == tnext || immediateEvent)
  {
    logDebug("event found!!! " + std::to_string(time));

    for (size_t i = 0; i < fmus.size(); ++i)
    {
      if (0 == nStates[i])
        continue;

      status = fmus[i]->getDerivatives(states_der[i]);
      if (oms_status_ok != status) return status;
    }
    
    // Enter event mode and handle discrete state updates for each FMU
    for (size_t i = 0; i < fmus.size(); ++i)
    {
      fmistatus = fmi2_enterEventMode(fmus[i]->getFMU());
      if (fmi2OK != fmistatus) logError_FMUCall("fmi2_enterEventMode", fmus[i]);

      fmus[i]->doEventIteration();
    }

    updateInputs(eventGraph);

    for (size_t i = 0; i < fmus.size(); ++i)
    {
      fmistatus = fmi2_enterContinuousTimeMode(fmus[i]->getFMU());
      if (fmi2OK != fmistatus) logError_FMUCall("fmi2_enterContinuousTimeMode", fmus[i]);
    }

    // find next time event
    tnext = end_time+1.0;
    for (size_t i = 0; i < fmus.size(); ++i)
    {
      if (fmus[i]->getEventInfo()->nextEventTimeDefined && (tnext > fmus[i]->getEventInfo()->nextEventTime))
        tnext = fmus[i]->getEventInfo()->nextEventTime;

      if(fmus[i]->getEventInfo()->terminateSimulation)
      {
        logInfo("Simulation terminated by FMU " + std::string(fmus[i]->getFullCref()) + " at time " + std::to_string(time));
        getModel().setStopTime(time);
      }
    }

    tnext_is_event = tnext <= end_time;
    tnext = std::min(tnext, end_time);

    logDebug("tnext: " + std::to_string(tnext));

    // emit the right limit of the event
    if (isTopLevelSystem())
      getModel().emit(time, true);

    // The solver always needs a reset, if results are interpolated from values beyond the current time.
    bool resetSolver = is_interpolated;
    for (size_t i = 0; i < fmus.size(); ++i)
    {
      if (0 == nStates[i])
        continue;

      std::vector<double> prev_values;
      prev_values.reserve(nStates[i]);

      // Check whether state values have changed due to the event
      prev_values.assign(states[i], states[i] + nStates[i]);

      status = fmus[i]->getContinuousStates(states[i]);
      if (oms_status_ok != status) return status;

      for (int k = 0; k < nStates[i]; k++)
        resetSolver = resetSolver || states[i][k] != prev_values[k];

      // Check whether derivative values have changed due to the event
      prev_values.assign(states_der[i], states_der[i] + nStates[i]);

      status = fmus[i]->getDerivatives(states_der[i]);
      if (oms_status_ok != status) return status;

      for (int k = 0; k < nStates[i]; k++)
        resetSolver = resetSolver || states_der[i][k] != prev_values[k];
    }

    for (size_t j=0, k=0; j < fmus.size(); ++j)
      for (size_t i=0; i < nStates[j]; ++i, ++k)
        NV_Ith_S(solverData.cvode.y, k) = states[j][i];

    if (resetSolver) {
      if (solverMethod == oms_solver_sc_cvode)
        flag = CVodeReInit(solverData.cvode.mem, time, solverData.cvode.y);
      else if (solverMethod == oms_solver_sc_arkode)
        flag = ARKStepReInit(solverData.cvode.mem, NULL, cvode_rhs, time, solverData.cvode.y);
      if (flag < 0) return logError("SUNDIALS_ERROR: CVodeReInit() failed with flag = " + std::to_string(flag));
    }

    return oms_status_ok;
  }

  if (flag >= 0) // Some kind of success
    logDebug("CVode completed successfully at t = " + std::to_string(time));
  else
    return logError("CVode failed with flag = " + std::to_string(flag));

  return oms_status_ok;
}

oms_status_enu_t oms::SystemSC::stepUntil(double stopTime)
{
  CallClock callClock(clock);
  const double startTime=time;

  if (Flags::ProgressBar())
    logInfo("step SC system [" + std::to_string(startTime) + "; " + std::to_string(stopTime) + "] with step size [" + std::to_string(initialStepSize) + "; " + std::to_string(minimumStepSize) + "; " + std::to_string(maximumStepSize) + "]");

  // main simulation loop
  oms_status_enu_t status = oms_status_ok;
  double endTime = std::min(stopTime, getModel().getStopTime());
  double lastTime = time;
  
  // fprintf(stderr, "SystemSC::stepUntil(%g):\n", stopTime);

  while (time < endTime && oms_status_ok == status)
  {
    double tmp = time;
    // fprintf(stderr, "  step from %g", time);
    if (solverMethod == oms_solver_sc_explicit_euler)
      status = doStepEuler(endTime);
    else if (solverMethod == oms_solver_sc_cvode || solverMethod == oms_solver_sc_arkode)
      status = doStepCVODE(endTime);
    else
      return logError_InternalError;

    // fprintf(stderr, " to %g: h = %g\n", time, time - tmp);

    if (status != oms_status_ok)
      logWarning("Bad return code at time " + std::to_string(time));

    // Check whether stopping time has changed due to a request from an FMU
    if (getModel().getStopTime() < endTime)
      endTime = getModel().getStopTime();

    if (isTopLevelSystem() && Flags::ProgressBar() && time > lastTime + maximumStepSize)
    {
      Log::ProgressBar(startTime, stopTime, time);
      lastTime = time;
    }
  }

  if (isTopLevelSystem() && Flags::ProgressBar())
    Log::TerminateBar();

  return status;
}

oms_status_enu_t oms::SystemSC::updateInputs(DirectedGraph& graph, double tolerance)
{
  CallClock callClock(clock);
  oms_status_enu_t status, return_status = oms_status_ok;
  int loopNum = 0;

  // input := output
  const std::vector< scc_t >& sortedConnections = graph.getSortedConnections();
  updateAlgebraicLoops(sortedConnections, graph);

  for(size_t i=0; i<sortedConnections.size(); i++)
  {
    if (!sortedConnections[i].thisIsALoop)
    {
      int output = sortedConnections[i].connections[0].first;
      int input = sortedConnections[i].connections[0].second;

      if (graph.getNodes()[input].getType() == oms_signal_type_real)
      {
        double value = 0.0;
        
        // Fast path: Use cached nodes if available
        const std::vector<DirectedGraph::CachedNode>& cachedNodes = graph.getCachedNodes();
        if (!cachedNodes.empty() && output < cachedNodes.size() && input < cachedNodes.size())
        {
          const DirectedGraph::CachedNode& outNode = cachedNodes[output];
          const DirectedGraph::CachedNode& inNode = cachedNodes[input];
          
          // If both nodes are FMU components with cached value references, use direct FMI calls
          ComponentFMUME* outFMU = dynamic_cast<ComponentFMUME*>(outNode.cachedComponent);
          ComponentFMUME* inFMU = dynamic_cast<ComponentFMUME*>(inNode.cachedComponent);
          
          if (outFMU && inFMU && outNode.cachedValueRef != 0 && inNode.cachedValueRef != 0)
          {
            // Direct FMI call - bypasses all ComRef lookups
            fmi2ValueReference outVR = outNode.cachedValueRef;
            fmi2ValueReference inVR = inNode.cachedValueRef;
            
            if (fmi2OK != fmi2_getReal(outFMU->getFMU(), &outVR, 1, &value))
              return logError("Failed to get real value from FMU");
            
            /* check for unit conversion and suppressUnitConversion and set the value multiplied by factor,
             * by default, factor = 1.0, (e.g) mm to m will be (factor*value) => (10^-3 * value)
            */
            if (!sortedConnections[i].suppressUnitConversion)
              value = sortedConnections[i].factor * value;
            
            if (fmi2OK != fmi2_setReal(inFMU->getFMU(), &inVR, 1, &value))
              return logError("Failed to set real value to FMU");
          }
          else
          {
            // Fallback to normal path if caching didn't work
            if (oms_status_ok != getReal(graph.getNodes()[output].getName(), value)) return oms_status_error;
            if (!sortedConnections[i].suppressUnitConversion)
              value = sortedConnections[i].factor * value;
            if (oms_status_ok != setReal(graph.getNodes()[input].getName(), value)) return oms_status_error;
          }
        }
        else
        {
          // Original path when cache not available
          if (oms_status_ok != getReal(graph.getNodes()[output].getName(), value)) return oms_status_error;
          /* check for unit conversion and suppressUnitConversion and set the value multiplied by factor,
           * by default, factor = 1.0, (e.g) mm to m will be (factor*value) => (10^-3 * value)
          */
          if (sortedConnections[i].suppressUnitConversion)
            value = value;
          else
            value = sortedConnections[i].factor*value;

          if (oms_status_ok != setReal(graph.getNodes()[input].getName(), value)) return oms_status_error;
        }
      }
      else if (graph.getNodes()[input].getType() == oms_signal_type_integer || graph.getNodes()[input].getType() == oms_signal_type_enum)
      {
        int value = 0;
        
        // Fast path: Use cached nodes if available
        const std::vector<DirectedGraph::CachedNode>& cachedNodes = graph.getCachedNodes();
        if (!cachedNodes.empty() && output < cachedNodes.size() && input < cachedNodes.size())
        {
          ComponentFMUME* outFMU = dynamic_cast<ComponentFMUME*>(cachedNodes[output].cachedComponent);
          ComponentFMUME* inFMU = dynamic_cast<ComponentFMUME*>(cachedNodes[input].cachedComponent);
          
          if (outFMU && inFMU && cachedNodes[output].cachedValueRef != 0 && cachedNodes[input].cachedValueRef != 0)
          {
            fmi2ValueReference outVR = cachedNodes[output].cachedValueRef;
            fmi2ValueReference inVR = cachedNodes[input].cachedValueRef;
            
            if (fmi2OK != fmi2_getInteger(outFMU->getFMU(), &outVR, 1, &value))
              return logError("Failed to get integer value from FMU");
            if (fmi2OK != fmi2_setInteger(inFMU->getFMU(), &inVR, 1, &value))
              return logError("Failed to set integer value to FMU");
          }
          else
          {
            if (oms_status_ok != getInteger(graph.getNodes()[output].getName(), value)) return oms_status_error;
            if (oms_status_ok != setInteger(graph.getNodes()[input].getName(), value)) return oms_status_error;
          }
        }
        else
        {
          if (oms_status_ok != getInteger(graph.getNodes()[output].getName(), value)) return oms_status_error;
          if (oms_status_ok != setInteger(graph.getNodes()[input].getName(), value)) return oms_status_error;
        }
      }
      else if (graph.getNodes()[input].getType() == oms_signal_type_boolean)
      {
        bool value = false;
        
        // Fast path: Use cached nodes if available
        const std::vector<DirectedGraph::CachedNode>& cachedNodes = graph.getCachedNodes();
        if (!cachedNodes.empty() && output < cachedNodes.size() && input < cachedNodes.size())
        {
          ComponentFMUME* outFMU = dynamic_cast<ComponentFMUME*>(cachedNodes[output].cachedComponent);
          ComponentFMUME* inFMU = dynamic_cast<ComponentFMUME*>(cachedNodes[input].cachedComponent);
          
          if (outFMU && inFMU && cachedNodes[output].cachedValueRef != 0 && cachedNodes[input].cachedValueRef != 0)
          {
            fmi2ValueReference outVR = cachedNodes[output].cachedValueRef;
            fmi2ValueReference inVR = cachedNodes[input].cachedValueRef;
            
            int boolValue = 0;
            if (fmi2OK != fmi2_getBoolean(outFMU->getFMU(), &outVR, 1, &boolValue))
              return logError("Failed to get boolean value from FMU");
            if (fmi2OK != fmi2_setBoolean(inFMU->getFMU(), &inVR, 1, &boolValue))
              return logError("Failed to set boolean value to FMU");
          }
          else
          {
            if (oms_status_ok != getBoolean(graph.getNodes()[output].getName(), value)) return oms_status_error;
            if (oms_status_ok != setBoolean(graph.getNodes()[input].getName(), value)) return oms_status_error;
          }
        }
        else
        {
          if (oms_status_ok != getBoolean(graph.getNodes()[output].getName(), value)) return oms_status_error;
          if (oms_status_ok != setBoolean(graph.getNodes()[input].getName(), value)) return oms_status_error;
        }
      }
      else
        return logError_InternalError;
    }
    else
    {
      status = solveAlgLoop(graph, loopNum, tolerance);
      if (oms_status_ok != status)
      {
        forceLoopsToBeUpdated();
        if (status > return_status)
          return_status = status;
      }
      loopNum++;
    }
  }

  return return_status;
}

oms_status_enu_t oms::SystemSC::saveInputs(DirectedGraph& graph, std::vector<double>& saved_inputs)
{
    CallClock callClock(clock);
    oms_status_enu_t status;
    int loopNum = 0;

    // input := output
    const std::vector< scc_t >& sortedConnections = graph.getSortedConnections();
    updateAlgebraicLoops(sortedConnections, graph);

    saved_inputs.clear();

    for (int i = 0; i < sortedConnections.size(); i++)
    {
        if (!sortedConnections[i].thisIsALoop)
            continue;

        for (std::pair<int, int> conn : sortedConnections[i].connections) {
            int input = conn.second;

            if (graph.getNodes()[input].getType() == oms_signal_type_real)
            {
                double value = 0.0;
                if (oms_status_ok != getReal(graph.getNodes()[input].getName(), value)) return oms_status_error;

                saved_inputs.push_back(value);
            }
        }
    }

    return oms_status_ok;
}

oms_status_enu_t oms::SystemSC::restoreInputs(DirectedGraph& graph, const std::vector<double>& saved_inputs)
{
    CallClock callClock(clock);
    oms_status_enu_t status;

    // input := output
    const std::vector< scc_t >& sortedConnections = graph.getSortedConnections();

    auto it = saved_inputs.cbegin();

    for (int i = 0; i < sortedConnections.size(); i++)
    {
        if (!sortedConnections[i].thisIsALoop)
            continue;

        for (std::pair<int,int> conn : sortedConnections[i].connections) {
            int input = conn.second;

            if (graph.getNodes()[input].getType() == oms_signal_type_real)
            {
                double value = *it++;
                if (oms_status_ok != setReal(graph.getNodes()[input].getName(), value)) return oms_status_error;
            }
        }
    }

    return oms_status_ok;
}
