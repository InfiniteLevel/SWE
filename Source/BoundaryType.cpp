#include "BoundaryType.hpp"

BoundaryType stringToBoundaryType(std::string str, BoundaryType defaultType) {
  if(str == "Wall"){
    return BoundaryType::Wall;
  }else if(str == "Inflow"){
    return BoundaryType::Inflow;
  }else if(str == "Connect"){
    return BoundaryType::Connect;
  }else if(str == "Passive"){
    return BoundaryType::Passive;
  }else if(str == "Outflow"){
    return BoundaryType::Outflow;
  }
  return defaultType;
}