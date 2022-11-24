#include <netcdf.h>

#include "TsunamiScenario.hpp"

#include <cmath>

Scenarios::TsunamiScenario::TsunamiScenario(std::string filename, double simulationEndTime, BoundaryType boundaryType):
    Scenario(),
    filename_(filename),
    simulationEndTime_(simulationEndTime),
    boundaryType_(boundaryType) {
        
    }


RealType Scenarios::TsunamiScenario::getWaterHeight(RealType x, RealType y) const { 
    return RealType(-fmin(getOriginalBathymetry(x, y), 0));
}

RealType Scenarios::TsunamiScenario::getDisplacement(RealType x, RealType y) const { 
    if(x < -500  || 500 < x || y < -500 || 500 < y){
        return RealType(0);
    }
    return RealType(5)*(sin(((x/RealType(500))+1)*M_PI)) * (-(y/RealType(500))*(y/RealType(500))+RealType(1));
}


RealType Scenarios::TsunamiScenario::getOriginalBathymetry(RealType x, RealType y) const{
    return RealType(-100);
}
RealType Scenarios::TsunamiScenario::getBathymetry([[maybe_unused]] RealType x, [[maybe_unused]] RealType y)
  const {
  return getOriginalBathymetry(x, y) + getDisplacement(x, y);
}

double Scenarios::TsunamiScenario::getEndSimulationTime() const { return double(60); }

BoundaryType Scenarios::TsunamiScenario::getBoundaryType([[maybe_unused]] BoundaryEdge edge) const {
  return BoundaryType::Wall;
}

RealType Scenarios::TsunamiScenario::getBoundaryPos(BoundaryEdge edge) const {
  if (edge == BoundaryEdge::Left) {
    return RealType(-10000);
  } else if (edge == BoundaryEdge::Right) {
    return RealType(10000);
  } else if (edge == BoundaryEdge::Bottom) {
    return RealType(-10000);
  } else {
    return RealType(10000);
  }
}
