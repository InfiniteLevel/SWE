#pragma once
#include <iostream>
#include "RealType.hpp"
#include <netcdf>

namespace netCDFIO {
  /**
     * @brief Opens a file and extracts the dimensions of an attribute
   */
  int getAttributeSize(const std::string& filename, const std::string& attribute);

  /**
     * @brief Opens a file and fetches the value of the first element of a specified attribute
   */
  RealType getFirstValue(const std::string& filename, const std::string& attribute);

  /**
     * @brief Opens a file and fetches the value of the last element of a specified attribute
   */
  RealType getLastValue(const std::string& filename, const std::string& attribute);

  /**
   * @brief Opens a file and fetches all values of a specified attribute. Mostly useful for attributes
   * containing a single value and not arrays.
   */
  std::string getAttribute(const std::string& filename, const std::string& attribute);
}
