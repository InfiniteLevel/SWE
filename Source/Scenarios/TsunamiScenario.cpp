#include "TsunamiScenario.hpp"

#include <cmath>
#include <cassert>
using namespace netCDF;

bool warnedAboutEmptyFilePath = false;

Scenarios::TsunamiScenario::TsunamiScenario(std::string &filenameBathymetry, std::string &filenameDisplacement, double simulationEndTime, BoundaryType boundaryTypeLeft, BoundaryType boundaryTypeTop, BoundaryType boundaryTypeRight, BoundaryType boundaryTypeBottom):
    Scenario(),
    filenameBathymetry_(filenameBathymetry),
    filenameDisplacement_(filenameDisplacement),
    simulationEndTime_(simulationEndTime),
    nxBathymetry_(getAttributeSize(filenameBathymetry, "x")),
    nyBathymetry_(getAttributeSize(filenameBathymetry, "y")),
    nxDisplacement_(getAttributeSize(filenameDisplacement, "x")),
    nyDisplacement_(getAttributeSize(filenameDisplacement, "y")),
    b_(nxBathymetry_, nyBathymetry_),
    d_(nxDisplacement_, nyDisplacement_),
    boundaries{
    getFirstValue(filenameBathymetry, "x"),
    getLastValue(filenameBathymetry, "x"),
    getFirstValue(filenameBathymetry, "y"),
    getLastValue(filenameBathymetry, "y")},
    boundariesDisplacement{
    getFirstValue(filenameDisplacement, "x"),
    getLastValue(filenameDisplacement, "x"),
    getFirstValue(filenameDisplacement, "y"),
    getLastValue(filenameDisplacement, "y")},
    dxBathymetry_((boundaries[1] - boundaries[0]) / (nxBathymetry_-1)),
    dyBathymetry_((boundaries[3] - boundaries[2]) / (nyBathymetry_-1)),
    dxDisplacement_((boundariesDisplacement[1] - boundariesDisplacement[0]) / (nxDisplacement_-1)),
    dyDisplacement_((boundariesDisplacement[3] - boundariesDisplacement[2]) / (nyDisplacement_-1)),
    boundaryTypeLeft_(boundaryTypeLeft),
    boundaryTypeTop_(boundaryTypeTop),
    boundaryTypeRight_(boundaryTypeRight),
    boundaryTypeBottom_(boundaryTypeBottom){
        readFiles();
    }


RealType Scenarios::TsunamiScenario::getWaterHeight(RealType x, RealType y) const { 
    return RealType(-fmin(getOriginalBathymetry(x, y), 0));
}

RealType Scenarios::TsunamiScenario::getDisplacement(RealType x, RealType y) const {
    if (boundariesDisplacement[0] <= x && x <= boundariesDisplacement[1] && boundariesDisplacement[2] <= y && y <= boundariesDisplacement[3]) {
      int scaledX     = int(round((x - boundariesDisplacement[0]) / dxDisplacement_));
      int scaledY     = int(round((y - boundariesDisplacement[2]) / dyDisplacement_));

      if (scaledX < 0)
        scaledX = 0;
      else if (scaledX > nxDisplacement_ - 1)
        scaledX = nxDisplacement_ - 1;
      if (scaledY < 0)
        scaledY = 0;
      else if (scaledY > nyDisplacement_ - 1)
        scaledY = nyDisplacement_ - 1;

      return d_[scaledX][scaledY];
    }
    return RealType(0.0);
}


RealType Scenarios::TsunamiScenario::getOriginalBathymetry(RealType x, RealType y) const{
  int scaledX     = int(round((x - boundaries[0]) / dxBathymetry_));
  int scaledY     = int(round((y - boundaries[2]) / dyBathymetry_));

  //rounding might create indices which are out of bounds
  if (scaledX < 0)
    scaledX = 0;
  else if (scaledX > nxBathymetry_ - 1)
    scaledX = nxBathymetry_ - 1;
  if (scaledY < 0)
    scaledY = 0;
  else if (scaledY > nyBathymetry_ - 1)
    scaledY = nyBathymetry_ - 1;

  return b_[scaledX][scaledY];
}

RealType Scenarios::TsunamiScenario::getBathymetry([[maybe_unused]] RealType x, [[maybe_unused]] RealType y)
  const {
   auto erg = getOriginalBathymetry(x, y) + getDisplacement(x, y);
  if(-20 <= erg && erg < 0){
    return RealType(-20);
  }else if (0 <= erg && erg <= 20){
    return RealType(20);
  }
  return erg;
}

double Scenarios::TsunamiScenario::getEndSimulationTime() const { return simulationEndTime_; }

BoundaryType Scenarios::TsunamiScenario::getBoundaryType([[maybe_unused]] BoundaryEdge edge) const {
  if(edge == BoundaryEdge::Left){
    return boundaryTypeLeft_;
  } if(edge == BoundaryEdge::Top){
    return boundaryTypeTop_;
  } if(edge == BoundaryEdge::Right){
    return boundaryTypeRight_;
  } if(edge == BoundaryEdge::Bottom){
    return boundaryTypeBottom_;
  }
}

RealType Scenarios::TsunamiScenario::getBoundaryPos(BoundaryEdge edge) const {
  if (edge == BoundaryEdge::Left) {
    return boundaries[0];
  } else if (edge == BoundaryEdge::Right) {
    return boundaries[1];
  } else if (edge == BoundaryEdge::Bottom) {
    return boundaries[2];
  } else {
    return boundaries[3];
  }
}


void Scenarios::TsunamiScenario::readFiles() {
  NcFile bathymetryFile(filenameBathymetry_, NcFile::read);
  NcVar bath = bathymetryFile.getVar("z");
  assert(int(bath.getDim(1).getSize()) == nxBathymetry_);
  assert(int(bath.getDim(0).getSize()) == nyBathymetry_);

  // Initialization of bathymetry values in b_
  for (int j = 0; j < nyBathymetry_; j++) {
    for (int i = 0; i < nxBathymetry_; i++) {
      RealType tem;
      bath.getVar(std::vector<size_t>{static_cast<unsigned long>(j), static_cast<unsigned long>(i)}, &tem);
      b_[i][j] = tem;
    }
  }

  NcFile displacementFile(filenameDisplacement_, NcFile::read);
  NcVar displ = displacementFile.getVar("z");
  assert(int(displ.getDim(1).getSize()) == nxDisplacement_);
  assert(int(displ.getDim(0).getSize()) == nyDisplacement_);

  // Initialization of displacement values in d_
  for (int j = 0; j < nyDisplacement_; j++) {
    for (int i = 0; i < nxDisplacement_; i++) {
      RealType tem;
      displ.getVar(std::vector<size_t>{static_cast<unsigned long>(j), static_cast<unsigned long>(i)}, &tem);
      d_[i][j] = tem;
    }
  }
}

int Scenarios::TsunamiScenario::getAttributeSize(const std::string& filename, const std::string& attribute) {
  if(filename == "" && !warnedAboutEmptyFilePath){
    warnedAboutEmptyFilePath = true;
    std::cout << "Warning: You are using the default (empty) path for the bathymetry or displacement file. This may cause problems. To see how to pass paths, call the program with the --help flag.\n";
  }
  NcFile file(filename, NcFile::read);
  NcVar  attr = file.getVar(attribute);
  return int(attr.getDim(0).getSize());
}

RealType Scenarios::TsunamiScenario::getFirstValue(const std::string& filename, const std::string& attribute) {
    NcFile file(filename, NcFile::read);
    NcVar attr = file.getVar(attribute);
    RealType res;
    attr.getVar(std::vector<size_t>{0}, &res);
    return res;
}

RealType Scenarios::TsunamiScenario::getLastValue(const std::string& filename, const std::string& attribute) {
    NcFile file(filename, NcFile::read);
    NcVar attr = file.getVar(attribute);
    size_t maxIndex = attr.getDim(0).getSize() - 1;
    RealType res;
    attr.getVar(std::vector<size_t>{maxIndex}, &res);
    return res;
}

