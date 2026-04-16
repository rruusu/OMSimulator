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

#ifndef _OMS_COMPONENT_FMU_BASE_H_
#define _OMS_COMPONENT_FMU_BASE_H_

#include "Component.h"
#include "ComRef.h"
#include "DirectedGraph.h"
#include "ResultWriter.h"
#include "Snapshot.h"
#include "Values.h"
#include "Variable.h"

#include <fmi4c.h>
#include <map>
#include <pugixml.hpp>
#include <string>
#include <unordered_map>
#include <vector>

namespace oms
{
  class System;

  /**
   * @brief Common base class for FMU-based components (CS and ME).
   *
   * Holds the shared FMU handle, variable storage, and the node-based
   * get/set API that uses pre-resolved DirectedGraph::CachedNode entries
   * to call FMI APIs with cached value references directly, bypassing all
   * ComRef string lookups during the simulation hot-path.
   */
  class ComponentFMUBase : public Component
  {
  public:
    virtual ~ComponentFMUBase();

    const FMUInfo* getFMUInfo() const { return &(this->fmuInfo); }

    // ---- ComRef-based get/set (overrides Component virtuals) ----
    oms_status_enu_t getBoolean(const ComRef& cref, bool& value);
    oms_status_enu_t getBoolean(const fmi2ValueReference& vr, bool& value);
    oms_status_enu_t getInteger(const ComRef& cref, int& value);
    oms_status_enu_t getInteger(const fmi2ValueReference& vr, int& value);
    oms_status_enu_t getReal(const ComRef& cref, double& value);
    oms_status_enu_t getReal(const fmi2ValueReference& vr, double& value);
    oms_status_enu_t getString(const ComRef& cref, std::string& value);
    oms_status_enu_t getString(const fmi2ValueReference& vr, std::string& value);
    oms_status_enu_t setBoolean(const ComRef& cref, bool value);
    oms_status_enu_t setInteger(const ComRef& cref, int value);
    oms_status_enu_t setReal(const ComRef& cref, double value);
    oms_status_enu_t setString(const ComRef& cref, const std::string& value);
    oms_status_enu_t setUnit(const ComRef& cref, const std::string& value);

    // ---- Node-based get/set (overrides Component virtuals) ----
    // These accept a pre-resolved CachedNode from a DirectedGraph and use the
    // cached fmi2ValueReference to call FMI APIs without any ComRef lookup.
    oms_status_enu_t getBoolean(const DirectedGraph::CachedNode& node, bool& value);
    oms_status_enu_t getInteger(const DirectedGraph::CachedNode& node, int& value);
    oms_status_enu_t getReal(const DirectedGraph::CachedNode& node, double& value);
    oms_status_enu_t getString(const DirectedGraph::CachedNode& node, std::string& value);
    oms_status_enu_t setBoolean(const DirectedGraph::CachedNode& node, bool value);
    oms_status_enu_t setInteger(const DirectedGraph::CachedNode& node, int value);
    oms_status_enu_t setReal(const DirectedGraph::CachedNode& node, double value);
    oms_status_enu_t setString(const DirectedGraph::CachedNode& node, const std::string& value);

    fmiHandle* getFMU() { return fmu; }
    const std::vector<Variable>& getAllVariables() const { return allVariables; }

    Values& getValues() { return values; }
    oms_status_enu_t setValuesResources(Values& values);
    oms_status_enu_t updateOrDeleteStartValueInReplacedComponent(std::vector<std::string>& warningList);
    oms_status_enu_t deleteStartValue(const ComRef& cref);

    oms_status_enu_t setFaultInjection(const ComRef& signal, oms_fault_type_enu_t faultType, double faultValue);

    oms_status_enu_t newResources(const std::string& ssvFilename, const std::string& ssmFilename, bool externalResources);
    oms_status_enu_t deleteReferencesInSSD(const std::string& filename);
    oms_status_enu_t deleteResourcesInSSP(const std::string& filename);

    oms_status_enu_t registerSignalsForResultFile(ResultWriter& resultFile);
    oms_status_enu_t updateSignals(ResultWriter& resultWriter);
    oms_status_enu_t addSignalsToResults(const char* regex);
    oms_status_enu_t removeSignalsFromResults(const char* regex);

    void getFilteredSignals(std::vector<Connector>& filteredSignals) const;

    void getFilteredUnitDefinitionsToSSD(std::map<std::string, std::map<std::string, std::string>>& unitDefinitions);
    void getFilteredEnumerationDefinitionsToSSD(std::map<std::string, std::map<std::string, std::string>>& enumerationDefinitions);
    oms_status_enu_t exportToSSV(pugi::xml_node& ssvNode);
    oms_status_enu_t exportToSSVTemplate(pugi::xml_node& ssvNode, Snapshot& snapshot);
    oms_status_enu_t exportToSSMTemplate(pugi::xml_node& ssmNode);

    oms_status_enu_t getVariableIndex(const oms::ComRef &cref, int &index);
    Variable* getVariable(const ComRef& cref);

    oms_status_enu_t setResourcesHelper1(Values values);
    oms_status_enu_t setResourcesHelper2(Values values);

  protected:
    ComponentFMUBase(const ComRef& cref, oms_component_enu_t type, System* parentSystem, const std::string& fmuPath);

    // stop the compiler generating methods copying the object
    ComponentFMUBase(ComponentFMUBase const& copy);            ///< not implemented
    ComponentFMUBase& operator=(ComponentFMUBase const& copy); ///< not implemented

    oms_status_enu_t renameValues(const ComRef& oldCref, const ComRef& newCref);

    void dumpInitialUnknowns();
    void buildVariableIndexMap();  ///< Build ComRef to variable index lookup map for O(1) access

    ComRef getValidCref(ComRef cref);

  protected:
    fmi2CallbackLogger omsfmi2logger;
    fmiHandle* fmu = NULL;
    FMUInfo fmuInfo;

    std::vector<Variable> allVariables;
    std::vector<unsigned int> calculatedParameters;
    std::vector<unsigned int> derivatives;
    std::vector<unsigned int> inputs;
    std::vector<unsigned int> outputs;
    std::vector<unsigned int> parameters;
    std::vector<bool> exportVariables;

    Values values; ///< start values defined before instantiating the FMU and external inputs defined after initialization

    std::unordered_map<unsigned int /*result file var ID*/, unsigned int /*allVariables ID*/> resultFileMapping;
    std::unordered_map<ComRef, unsigned int> variableIndexMap;  ///< ComRef to allVariables index for O(1) lookup

    std::map<fmi2ValueReference, oms_fault_type_t> fib;  ///< fault injection blocks
  };
}

#endif
