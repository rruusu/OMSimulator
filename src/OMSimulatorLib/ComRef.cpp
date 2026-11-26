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

#include "ComRef.h"

#include <assert.h>
#include <cstring>
#include <mutex>
#include <regex>
#include <unordered_map>

// ---------------------------------------------------------------------------
// Process-wide intern pool
//
// Every unique label string (a dot-separated segment or a suffix) is stored
// exactly once here.  ComRef instances hold raw pointers into this pool;
// those pointers are stable for the lifetime of the process.
// ---------------------------------------------------------------------------
namespace
{
  // The map owns the string data via std::string keys; values are pointers
  // into those keys (std::unordered_map does NOT invalidate iterators / pointer
  // to key on insert, so key.c_str() stays valid forever).
  static std::unordered_map<std::string, const char*> s_internPool;
  static std::mutex s_internMutex;
}

/*static*/
const char* oms::ComRef::intern(const char* s, size_t len)
{
  std::lock_guard<std::mutex> lock(s_internMutex);
  // Build the lookup key without a heap allocation when possible by using the
  // std::string constructor that takes a pointer + length.
  std::string key(s, len);
  auto it = s_internPool.find(key);
  if (it != s_internPool.end())
    return it->second;
  // Insert new entry; the key string lives inside the map node.
  auto result = s_internPool.emplace(std::move(key), static_cast<const char*>(nullptr));
  // result.first->first is the stored std::string; point the value at its data.
  result.first->second = result.first->first.c_str();
  return result.first->second;
}

// ---------------------------------------------------------------------------
// Parsing helper
//
// Splits a raw path string (may be null) into interned parts_ and suffix_.
// Format:  seg0.seg1.seg2:suffix
//   - segments are separated by '.'
//   - the ':' suffix belongs to the LAST segment only
// ---------------------------------------------------------------------------
void oms::ComRef::parse(const char* path)
{
  parts_.clear();
  begin_ = 0;
  suffix_ = nullptr;
  dirty_ = true;

  if (!path || path[0] == '\0')
    return;

  const char* p = path;
  while (*p)
  {
    // Find end of current segment (stops at '.' or ':' or '\0').
    const char* seg_start = p;
    while (*p && *p != '.' && *p != ':')
      ++p;

    if (*p == ':')
    {
      // This segment has a suffix; intern the segment itself first.
      parts_.push_back(intern(seg_start, static_cast<size_t>(p - seg_start)));
      // Everything after ':' until end-of-string is the suffix.
      ++p; // skip ':'
      suffix_ = intern(p, strlen(p));
      break; // ':' can only appear once, and it ends the path
    }
    else
    {
      // *p == '.' or '\0'
      parts_.push_back(intern(seg_start, static_cast<size_t>(p - seg_start)));
      if (*p == '.')
        ++p; // skip '.'
    }
  }
}

// ---------------------------------------------------------------------------
// Cache rebuild
// ---------------------------------------------------------------------------
void oms::ComRef::rebuildCache() const
{
  cache_.clear();
  const size_t end = parts_.size();
  for (size_t i = begin_; i < end; ++i)
  {
    if (i != begin_)
      cache_ += '.';
    cache_ += parts_[i];
  }
  if (suffix_)
  {
    cache_ += ':';
    cache_ += suffix_;
  }
  dirty_ = false;
}

// ---------------------------------------------------------------------------
// Constructors / destructor
// ---------------------------------------------------------------------------

const std::regex re_ident("^[a-zA-Z][a-zA-Z0-9_]*$");

oms::ComRef::ComRef()
  : begin_(0), suffix_(nullptr), dirty_(true)
{
}

oms::ComRef::ComRef(const std::string& path)
  : begin_(0), suffix_(nullptr), dirty_(true)
{
  parse(path.c_str());
}

oms::ComRef::ComRef(const char* path)
  : begin_(0), suffix_(nullptr), dirty_(true)
{
  parse(path);
}

oms::ComRef::ComRef(const oms::ComRef& copy)
  : parts_(copy.parts_), begin_(copy.begin_), suffix_(copy.suffix_), dirty_(true)
{
}

oms::ComRef& oms::ComRef::operator=(const oms::ComRef& copy)
{
  if (&copy == this)
    return *this;

  parts_  = copy.parts_;
  begin_  = copy.begin_;
  suffix_ = copy.suffix_;
  dirty_  = true;
  return *this;
}

// ---------------------------------------------------------------------------
// c_str() / operator std::string()
// ---------------------------------------------------------------------------

const char* oms::ComRef::c_str() const
{
  if (dirty_)
    rebuildCache();
  return cache_.c_str();
}

oms::ComRef::operator std::string() const
{
  if (dirty_)
    rebuildCache();
  return cache_;
}

// ---------------------------------------------------------------------------
// Arithmetic
// ---------------------------------------------------------------------------

oms::ComRef oms::ComRef::operator+(const oms::ComRef& rhs) const
{
  // Concatenate lhs (without suffix) + rhs.
  // The result is built by combining the interned parts vectors.
  ComRef result;

  // Copy lhs parts (without suffix).
  const size_t lhs_end = parts_.size();
  for (size_t i = begin_; i < lhs_end; ++i)
    result.parts_.push_back(parts_[i]);

  // Copy rhs parts and suffix.
  const size_t rhs_end = rhs.parts_.size();
  for (size_t i = rhs.begin_; i < rhs_end; ++i)
    result.parts_.push_back(rhs.parts_[i]);

  result.suffix_ = rhs.suffix_;
  result.dirty_  = true;
  return result;
}

// ---------------------------------------------------------------------------
// Validity
// ---------------------------------------------------------------------------

/*static*/
bool oms::ComRef::isValidIdent(const std::string& ident)
{
  return std::regex_match(ident, re_ident);
}

bool oms::ComRef::isValidIdent() const
{
  return isValidIdent(c_str());
}

// ---------------------------------------------------------------------------
// Predicates
// ---------------------------------------------------------------------------

bool oms::ComRef::isEmpty() const
{
  // Empty means the textual form is empty. A cref parsed from ":suffix" holds
  // a single empty segment; it is non-empty while it has the suffix and
  // becomes empty once the suffix is popped.
  if (begin_ >= parts_.size())
    return true;
  return !suffix_ && parts_.size() - begin_ == 1 && parts_[begin_][0] == '\0';
}

bool oms::ComRef::hasSuffix() const
{
  return suffix_ != nullptr;
}

bool oms::ComRef::hasSuffix(const std::string& suffix) const
{
  return this->suffix() == suffix;
}

// ---------------------------------------------------------------------------
// Suffix accessors
// ---------------------------------------------------------------------------

std::string oms::ComRef::suffix() const
{
  return suffix_ ? std::string(suffix_) : std::string();
}

std::string oms::ComRef::pop_suffix()
{
  std::string suf = suffix();
  if (suffix_)
  {
    suffix_ = nullptr;
    dirty_  = true;
  }
  return suf;
}

bool oms::ComRef::pop_suffix(const std::string& suffix)
{
  if (!this->hasSuffix(suffix))
    return false;
  this->pop_suffix();
  return true;
}

// ---------------------------------------------------------------------------
// front() / pop_front()
// ---------------------------------------------------------------------------

oms::ComRef oms::ComRef::front() const
{
  // Return a ComRef whose only visible segment is parts_[begin_].
  // If that is also the last segment, include the suffix.
  ComRef result;
  if (begin_ < parts_.size())
  {
    result.parts_  = parts_;   // shared backing store (all interned pointers)
    result.begin_  = begin_;
    // Logically only expose one segment: set the end to begin_+1 by storing
    // only one element.  We rebuild from parts_ so just trim the copy.
    result.parts_.resize(begin_ + 1);
    result.suffix_ = (parts_.size() - begin_ == 1) ? suffix_ : nullptr;
    result.dirty_  = true;
  }
  return result;
}

oms::ComRef oms::ComRef::pop_front()
{
  ComRef result = this->front(); // O(1): one pointer copy + small vector copy

  if (begin_ < parts_.size())
  {
    ++begin_;
    // If we have exhausted all segments, clear the suffix too.
    if (begin_ >= parts_.size())
      suffix_ = nullptr;
    dirty_ = true;
  }

  return result;
}

// ---------------------------------------------------------------------------
// size()
// ---------------------------------------------------------------------------

size_t oms::ComRef::size() const
{
  if (dirty_)
    rebuildCache();
  return cache_.size();
}

// ---------------------------------------------------------------------------
// isRootOf()
// ---------------------------------------------------------------------------

bool oms::ComRef::isRootOf(ComRef child) const
{
  ComRef root(*this);
  while (!root.isEmpty())
  {
    if (child.pop_front() != root.pop_front())
      return false;
  }
  return true;
}

// ---------------------------------------------------------------------------
// Comparison operators
// ---------------------------------------------------------------------------

bool oms::operator==(const oms::ComRef& lhs, const oms::ComRef& rhs)
{
  return (0 == strcmp(lhs.c_str(), rhs.c_str()));
}

bool oms::operator!=(const oms::ComRef& lhs, const oms::ComRef& rhs)
{
  return !(lhs == rhs);
}

bool oms::operator<(const oms::ComRef& lhs, const oms::ComRef& rhs)
{
  return (0 < strcmp(lhs.c_str(), rhs.c_str()));
}
