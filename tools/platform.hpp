#pragma once
// The platform a table is built on, for its provenance line (docs/evidence/TABLE_ALL.md, "The builders' corners on
// Linux": October's tables were built on the Mac, tonight's on backhouse, and the two round differently).
#include <string>

#include <sys/utsname.h>

namespace crucible::tools {

inline std::string platform() {
  struct utsname u {};
  std::string s = uname(&u) == 0 ? std::string(u.sysname) + " " + u.machine : std::string("unknown OS");
#if defined(__clang__)
  s += ", clang " __clang_version__;
#elif defined(__GNUC__)
  s += ", gcc " __VERSION__;
#endif
  return s;
}

}  // namespace crucible::tools
