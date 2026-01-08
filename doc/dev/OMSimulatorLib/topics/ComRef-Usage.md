# OMSimulator ComRef Usage Guide

## Overview

`oms::ComRef` is the primary type for representing component references in OMSimulator. A component reference is a qualified hierarchical name used to identify simulation elements including models, systems, components (FMUs), variables, connectors, and buses within the FMI/SSP co-simulation structure.

**Definition Location:**
- Header: `src/OMSimulatorLib/ComRef.h`
- Implementation: `src/OMSimulatorLib/ComRef.cpp`

## Syntax and Notation

### Hierarchical Separator: `.`
Component references use the dot character to represent hierarchical relationships:

```cpp
"model"                          // Single component
"system.component"               // Component within a system
"model.system.fmu.variable"      // Deep hierarchy: variable in FMU in system in model
```

### Suffix Notation: `:`
The colon character introduces a suffix for attributes or filenames:

```cpp
"component:resources/file.txt"   // Component with file path suffix
"fmu:modelDescription.xml"       // FMU with specific file suffix
"system:attribute"               // System with attribute suffix
```

### Valid Identifier Rules
Individual components must match the regex: `^[a-zA-Z][a-zA-Z0-9_]*$`

**Valid:**
- `myComponent`
- `Component1`
- `My_Component_123`

**Invalid:**
- `1component` (starts with digit)
- `my-component` (contains hyphen)
- `my.component` (dot is separator, not part of identifier)

## Class Definition

```cpp
namespace oms {
  class ComRef {
  public:
    ComRef();
    ComRef(const std::string& path);
    ComRef(const char* path);
    ~ComRef();

    // Copy semantics
    ComRef(const ComRef& copy);
    ComRef& operator=(const ComRef& copy);
    
    // Concatenation (WARNING: removes left operand's suffix!)
    ComRef operator+(const ComRef& rhs) const;
    
    // String conversion
    const char* c_str() const { return cref; }
    operator std::string() const { return std::string(cref); }
    size_t size() const;
    
    // Validation
    static bool isValidIdent(const std::string& ident);
    bool isValidIdent() const;
    bool isEmpty() const;
    bool isRootOf(ComRef child) const;
    
    // Hierarchy navigation
    ComRef front() const;      // Non-mutating: returns first component
    ComRef pop_front();        // MUTATING: removes and returns first component
    
    // Suffix operations
    bool hasSuffix() const;
    bool hasSuffix(const std::string& suffix) const;
    std::string suffix() const;
    std::string pop_suffix();  // MUTATING: removes and returns suffix
    bool pop_suffix(const std::string& suffix);

  private:
    char* cref;  // Managed C-string using RAII
  };

  // Comparison operators
  bool operator==(const ComRef& lhs, const ComRef& rhs);
  bool operator!=(const ComRef& lhs, const ComRef& rhs);
  bool operator<(const ComRef& lhs, const ComRef& rhs);
}

// Hash support for unordered containers
namespace std {
  template <>
  struct hash<oms::ComRef> {
    size_t operator()(const oms::ComRef& cref) const {
      return hash<std::string>()(std::string(cref));
    }
  };
}
```

### Memory Management
ComRef uses RAII with a private `char* cref` member:
- Construction allocates memory via `allocateAndCopyString()` helper (from `OMSString.h`)
- Copy operations create independent copies
- Destructor automatically releases memory (`delete[] cref`)
- Self-assignment protection in `operator=`

## API Reference

| Method | Mutating? | Return Type | Description |
|--------|-----------|-------------|-------------|
| `ComRef()` | N/A | - | Default constructor (empty ComRef) |
| `ComRef(const std::string&)` | N/A | - | Construct from std::string |
| `ComRef(const char*)` | N/A | - | Construct from C-string |
| `isValidIdent()` const | No | `bool` | Check if current ComRef is valid identifier |
| `static isValidIdent(const std::string&)` | N/A | `bool` | Check if string is valid identifier |
| `isEmpty()` const | No | `bool` | Check if ComRef is empty |
| `isRootOf(ComRef)` const | No | `bool` | Check if this is root of child path |
| `front()` const | No | `ComRef` | Get first component without modification |
| `pop_front()` | **Yes** | `ComRef` | Remove and return first component |
| `hasSuffix()` const | No | `bool` | Check if suffix exists |
| `hasSuffix(const std::string&)` const | No | `bool` | Check for specific suffix |
| `suffix()` const | No | `std::string` | Get suffix as string |
| `pop_suffix()` | **Yes** | `std::string` | Remove and return suffix |
| `pop_suffix(const std::string&)` | **Yes** | `bool` | Remove specific suffix if match |
| `c_str()` const | No | `const char*` | Get C-string pointer |
| `size()` const | No | `size_t` | Get string length |
| `operator std::string()` const | No | `std::string` | Convert to std::string |
| `operator+(const ComRef&)` const | No | `ComRef` | Concatenate with `.` (removes left suffix!) |
| `operator==(const ComRef&, const ComRef&)` | No | `bool` | Equality comparison |
| `operator!=(const ComRef&, const ComRef&)` | No | `bool` | Inequality comparison |
| `operator<(const ComRef&, const ComRef&)` | No | `bool` | Lexicographic ordering |

## Common Usage Patterns

### Pattern 1: Hierarchical Component Lookup

The most common pattern uses `pop_front()` to traverse the component hierarchy recursively:

```cpp
// From System.cpp:191-205
oms::Component* oms::System::getComponent(const oms::ComRef& cref)
{
  oms::ComRef tail(cref);
  oms::ComRef front = tail.pop_front();

  auto subsystem = subsystems.find(front);
  if (subsystem != subsystems.end())
    return subsystem->second->getComponent(tail);

  auto component = components.find(front);
  if (component != components.end())
    return component->second;

  return nullptr;
}
```

**Explanation:**
1. Create mutable copy `tail` of input ComRef
2. Extract first component with `pop_front()` (mutates `tail`)
3. Check if first component matches a subsystem → recurse with remaining `tail`
4. Otherwise check if it matches a component at this level
5. Return `nullptr` if not found

### Pattern 2: Building Full Paths

Recursively concatenate parent paths using `operator+`:

```cpp
// From System.cpp:165-173
oms::ComRef oms::System::getFullCref() const
{
  if (parentSystem)
    return parentSystem->getFullCref() + this->getCref();
  if (parentModel)
    return ComRef(parentModel->getCref()) + this->getCref();

  logError_InternalError;
  return this->getCref();
}
```

**Explanation:**
- Recurse up parent hierarchy
- Concatenate parent path + current component name
- Base case: no parent, return own name

### Pattern 3: Connection Creation with Parallel Decomposition

```cpp
// From System.cpp:1278-1292
oms_status_enu_t oms::System::addConnection(const oms::ComRef& crefA, 
                                             const oms::ComRef& crefB, 
                                             bool suppressUnitConversion)
{
  oms::ComRef tailA(crefA);
  oms::ComRef headA = tailA.pop_front();

  oms::ComRef tailB(crefB);
  oms::ComRef headB = tailB.pop_front();

  // if both A and B references the same subsystem, recurse into that subsystem
  if (headA == headB)
  {
    auto subsystem = subsystems.find(headA);
    if (subsystem != subsystems.end())
      return subsystem->second->addConnection(tailA, tailB, suppressUnitConversion);
  }
  // ... continue with local connection logic
}
```

**Explanation:**
- Decompose both connection endpoints simultaneously
- If both start with same component → recurse into that subsystem
- Otherwise handle as local connection at this level

### Pattern 4: Using ComRef as Map Keys

ComRef is designed to be used as map keys with proper comparison operators:

```cpp
// Common throughout codebase
std::map<ComRef, System*> subsystems;
std::map<ComRef, Component*> components;
std::unordered_map<ComRef, bool> exportConnectors;  // Uses hash specialization
std::map<ComRef, double> realStartValues;
std::map<ComRef, std::string> stringStartValues;

// Lookup
auto subsystem = subsystems.find(front);
if (subsystem != subsystems.end())
  return subsystem->second->getComponent(tail);
```

**Key Features:**
- `operator<` enables use in `std::map` (ordered containers)
- `std::hash<oms::ComRef>` specialization enables use in `std::unordered_map`
- Efficient lookups without string conversion

### Pattern 5: Result File Signal Registration

```cpp
// From ComponentFMUCS.cpp:1812
clock_id = resultFile.addSignal(
  std::string(getFullCref() + ComRef("$wallTime")), 
  "wall-clock time [s]", 
  SignalType_REAL
);

// And for variables (line 1822):
auto const &var = allVariables[i];
std::string name = std::string(getFullCref() + var.getCref());
```

**Explanation:**
- Concatenate component path with special signal names (e.g., `$wallTime`)
- Convert to `std::string` for API that expects strings
- Build full hierarchical names for result file signals

### Pattern 6: String Conversion in Logging

```cpp
// Common pattern throughout codebase
return logError("System \"" + std::string(getFullCref()) + 
                "\" does not contain system \"" + std::string(front) + "\"");

// Explicit conversion via operator
std::string message = "Component: " + std::string(cref);

// C-string for C APIs
const char* cstr = cref.c_str();
```

### Pattern 7: Values Storage

```cpp
// From Values.cpp:126-131
oms_status_enu_t oms::Values::setString(const ComRef& cref, const std::string& value)
{
  stringStartValues[cref] = value;
  return oms_status_ok;
}
```

**Explanation:**
- ComRef used directly as map key
- No conversion needed for storage/lookup
- Clean, type-safe API

### Pattern 8: XML Parsing with Conditional Concatenation

```cpp
// From System.cpp:850-859
ComRef startElement = ComRef(itConnectors->attribute("startElement").as_string());
ComRef startConnector = ComRef(itConnectors->attribute("startConnector").as_string());
ComRef endElement = ComRef(itConnectors->attribute("endElement").as_string());
ComRef endConnector = ComRef(itConnectors->attribute("endConnector").as_string());

ComRef crefA = startConnector;
if (!startElement.isEmpty())
  crefA = startElement + startConnector;
  
ComRef crefB = endConnector;
if (!endElement.isEmpty())
  crefB = endElement + endConnector;
```

**Explanation:**
- Parse connection endpoints from XML attributes
- Optionally prepend element name if present
- Build full connector reference: `element.connector` or just `connector`

## Important Behaviors & Caveats

### Mutating vs Non-Mutating Methods

Most ComRef methods are **non-mutating** (const), but there are two critical exceptions:

**Non-Mutating (const):**
```cpp
ComRef original("a.b.c");
ComRef first = original.front();  // first = "a", original = "a.b.c" (unchanged)
```

**Mutating:**
```cpp
ComRef original("a.b.c");
ComRef first = original.pop_front();  // first = "a", original = "b.c" (MODIFIED!)

ComRef withSuffix("component:suffix");
std::string s = withSuffix.pop_suffix();  // s = "suffix", withSuffix = "component" (MODIFIED!)
```

**Implication:** Always create a copy if you need to preserve the original:
```cpp
ComRef tail(cref);  // Copy for mutation
ComRef front = tail.pop_front();  // Mutate the copy, not the original
```

### Operator+ Suffix Removal Behavior

**CRITICAL:** The `operator+` removes the left operand's suffix before concatenation:

```cpp
// From ComRef.cpp:79-87
oms::ComRef oms::ComRef::operator+(const oms::ComRef& rhs) const
{
  if (!this->hasSuffix())
    return oms::ComRef(std::string(*this) + "." + std::string(rhs));

  ComRef lhs(*this);
  lhs.pop_suffix();  // Remove suffix from left side!
  return oms::ComRef(std::string(lhs) + "." + std::string(rhs));
}
```

**Example:**
```cpp
ComRef a("component:suffix");
ComRef b("variable");
ComRef result = a + b;  
// result = "component.variable" (suffix removed!)
// NOT "component:suffix.variable"
```

**Rationale:** When building hierarchical paths, suffixes are attributes of the final component, not intermediate path elements.

### Comparison Semantics

Comparison operators use C-string comparison:

```cpp
// From ComRef.cpp:210-223
bool oms::operator==(const oms::ComRef& lhs, const oms::ComRef& rhs)
{
  return (0 == strcmp(lhs.c_str(), rhs.c_str()));
}

bool oms::operator<(const oms::ComRef& lhs, const oms::ComRef& rhs)
{
  return (0 < strcmp(lhs.c_str(), rhs.c_str()));
}
```

**Implications:**
- Lexicographic ordering suitable for `std::map`
- Case-sensitive comparison
- Fast comparison without string allocation

### Hash Support for Unordered Containers

```cpp
// From ComRef.h:88-98
namespace std {
  template <>
  struct hash<oms::ComRef> {
    size_t operator()(const oms::ComRef& cref) const {
      return hash<std::string>()(std::string(cref));
    }
  };
}
```

Enables use in `std::unordered_map` and `std::unordered_set`.

## Common Pitfalls

### 1. Forgetting that `pop_front()` Mutates

**Problem:**
```cpp
ComRef cref("a.b.c");
ComRef front = cref.pop_front();  // cref is now "b.c" (OOPS!)
someFunction(cref);  // Passes modified value!
```

**Solution:**
```cpp
ComRef tail(cref);  // Create a copy
ComRef front = tail.pop_front();  // Mutate the copy
someFunction(cref);  // Original unchanged
```

### 2. Assuming `operator+` Preserves Suffix

**Problem:**
```cpp
ComRef component("fmu:resources/model.fmu");
ComRef variable("x");
ComRef full = component + variable;
// Expecting: "fmu:resources/model.fmu.x"
// Actually:  "fmu.x" (suffix removed!)
```

**Solution:**
```cpp
// If you need to preserve suffix, handle it explicitly:
std::string suffix = component.suffix();
ComRef base(component);
base.pop_suffix();
ComRef full = base + variable;
// Then reattach suffix if needed
```

### 3. Not Validating External Input

**Problem:**
```cpp
ComRef cref(userInput);  // What if userInput = "123invalid" or "has-hyphen"?
```

**Solution:**
```cpp
if (!ComRef::isValidIdent(userInput)) {
  return logError("Invalid component identifier: " + userInput);
}
ComRef cref(userInput);
```

### 4. Comparing with String Instead of ComRef

**Problem:**
```cpp
ComRef cref("component");
if (cref == "component") { }  // Compilation error!
```

**Solution:**
```cpp
if (cref == ComRef("component")) { }  // Correct
// Or convert to string:
if (std::string(cref) == "component") { }
```

### 5. Using `front()` When You Mean `pop_front()`

**Problem:**
```cpp
ComRef cref("a.b.c");
while (!cref.isEmpty()) {
  ComRef first = cref.front();  // Infinite loop! cref never changes
  process(first);
}
```

**Solution:**
```cpp
ComRef tail(cref);
while (!tail.isEmpty()) {
  ComRef first = tail.pop_front();  // Correct: modifies tail
  process(first);
}
```

### 6. Memory Leak Concerns (Outdated)

**Not a Problem:** ComRef uses RAII and manages its own memory. The destructor automatically cleans up:

```cpp
{
  ComRef cref("temporary");
}  // Destructor called, memory freed automatically
```

## Best Practices

### When to Use ComRef vs std::string

**Use ComRef for:**
- Component identification and lookup
- Hierarchical path navigation
- Map keys for component storage
- Internal APIs and data structures
- Building paths with `operator+`

**Use std::string for:**
- Display and logging (via explicit conversion)
- External APIs that expect strings
- File paths and resource locations
- User-facing messages

### Traversal Pattern for Hierarchical Descent

```cpp
// Standard pattern: Create mutable copy, pop front in loop
ComRef tail(fullPath);
while (!tail.isEmpty()) {
  ComRef component = tail.pop_front();
  // Process component
  // Continue with tail (remaining path)
}
```

### Validation of External Input

```cpp
// Always validate identifiers from external sources
if (!ComRef::isValidIdent(xmlAttribute)) {
  return logError_InvalidIdent(xmlAttribute);
}
ComRef cref(xmlAttribute);
```

### Const Correctness

Most ComRef operations are const. Leverage this for better API design:

```cpp
// Good: const parameter indicates no modification
oms::Component* getComponent(const oms::ComRef& cref);

// Less clear: non-const suggests possible modification
oms::Component* getComponent(oms::ComRef& cref);
```

### String Conversion for Logging

Explicit conversion improves readability:

```cpp
// Explicit and clear
logError("Component \"" + std::string(cref) + "\" not found");

// Also works but less obvious
logError("Component \"" + std::string(cref.c_str()) + "\" not found");
```

## Quick Reference

### Construction
```cpp
ComRef empty;                        // Empty ComRef
ComRef cref("model.system.component");  // From string literal
ComRef cref(std::string(xmlAttr));   // From std::string
ComRef copy(original);               // Copy construction
```

### Validation
```cpp
if (ComRef::isValidIdent("name")) { }  // Static validation
if (cref.isValidIdent()) { }           // Validate current ComRef
if (cref.isEmpty()) { }                // Check if empty
```

### Navigation
```cpp
ComRef first = cref.front();         // Non-mutating peek
ComRef tail(cref);
ComRef first = tail.pop_front();     // Mutating extraction
```

### Concatenation
```cpp
ComRef full = parent + child;        // Adds "." separator (removes parent suffix!)
```

### Suffix Operations
```cpp
if (cref.hasSuffix()) { }            // Check for ":"
if (cref.hasSuffix("attr")) { }      // Check specific suffix
std::string s = cref.suffix();       // Get suffix (non-mutating)
std::string s = cref.pop_suffix();   // Remove suffix (mutating)
```

### String Conversion
```cpp
std::string s = std::string(cref);   // Explicit conversion
const char* c = cref.c_str();        // C-string pointer
size_t len = cref.size();            // String length
```

### Comparison
```cpp
if (cref1 == cref2) { }              // Equality
if (cref1 != cref2) { }              // Inequality
if (cref1 < cref2) { }               // Ordering (for std::map)
```

### Container Usage
```cpp
std::map<ComRef, Component*> components;           // Ordered map
std::unordered_map<ComRef, bool> flags;            // Hash map (needs std::hash)
std::set<ComRef> uniqueRefs;                       // Ordered set
```

## Reference Locations

**Core Definition:**
- `src/OMSimulatorLib/ComRef.h` - Class declaration
- `src/OMSimulatorLib/ComRef.cpp` - Implementation

**Heavy Usage:**
- `src/OMSimulatorLib/System.cpp` - Hierarchical navigation, connection management
- `src/OMSimulatorLib/Component.cpp` - Component operations
- `src/OMSimulatorLib/Model.cpp` - Model-level operations
- `src/OMSimulatorLib/Values.cpp` - Start values storage
- `src/OMSimulatorLib/ComponentFMUCS.cpp` - Result file signal naming

**API Boundary:**
- `src/OMSimulatorLib/OMSimulator.cpp` - C API functions (convert to/from C strings)
- `include/OMSimulator/OMSimulator.h` - Public API (uses `const char*`)

**String Utilities:**
- `src/OMSimulatorLib/OMSString.h` - `allocateAndCopyString()` helper
