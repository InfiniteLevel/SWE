#include "ArtificialTsunamiScenario.hpp"

#include <cmath>


RealType Scenarios::ArtificialTsunamiScenario::getWaterHeight(RealType x, RealType y) const { 
    return RealType(-fmin(getOriginalBathymetry(x, y), 0));
}

RealType Scenarios::ArtificialTsunamiScenario::getDisplacement(RealType x, RealType y) const { 
    if(x < -500  || 500 < x || y < -500 || 500 < y){
        return RealType(0);
    }
    return RealType(5)*(sin(((x/RealType(500))+1)*M_PI)) * (-(y/RealType(500))*(y/RealType(500))+RealType(1));
}


RealType Scenarios::ArtificialTsunamiScenario::getOriginalBathymetry(RealType x, RealType y) const{
    return RealType(-100);
}
RealType Scenarios::ArtificialTsunamiScenario::getBathymetry([[maybe_unused]] RealType x, [[maybe_unused]] RealType y)
  const {
  auto erg = getOriginalBathymetry(x, y) + getDisplacement(x, y);
  if(-20 <= erg && erg < 0){
    return RealType(-20);
  }else if (0 <= erg && erg <= 20){
    return RealType(20);
  }
  return erg;
}

double Scenarios::ArtificialTsunamiScenario::getEndSimulationTime() const { return double(60); }

BoundaryType Scenarios::ArtificialTsunamiScenario::getBoundaryType([[maybe_unused]] BoundaryEdge edge) const {
  return BoundaryType::Wall;
}

RealType Scenarios::ArtificialTsunamiScenario::getBoundaryPos(BoundaryEdge edge) const {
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
