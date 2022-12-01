#include "CheckpointScenario.hpp"

#include <cmath>
#include <cassert>
using namespace netCDF;

Scenarios::CheckpointScenario::CheckpointScenario(std::string &filename):
    Scenario(),
    filename_(filename),
    simulationEndTime_(fetchSimulationEndTime()),
    nx_(getAttributeSize(filename, "x")),
    //currentCheckpoints_(calculateCurrentCheckpoints()), //not necessary, costs performance?
    ny_(getAttributeSize(filename, "y")),
    nTime_(getAttributeSize(filename_, "time")),
    totalCheckpoints_(fetchTotalCheckpoints()),
    currentTime_(getLastValue(filename_, "time")),
    b_(nx_, ny_),
    //maybe won't give an appropriate result, as time may be specified as unlimited, solution: add global attribute current number of timesteps, might be the same as currentCheckpoints
    h_(nx_, ny_),
    hu_(nx_, ny_),
    hv_(nx_, ny_),
    boundaries_{
    getLowerBound(filename_, "x"),
    getUpperBound(filename_, "x"),
    getLowerBound(filename_, "y"),
    getUpperBound(filename_, "y")},
    dx_(calculateDelta(filename_, "x")),
    dy_(calculateDelta(filename_, "y")),
    boundaryTypeLeft_(getBoundaryType("left-boundary")),
    boundaryTypeTop_(getBoundaryType("top-boundary")),
    boundaryTypeRight_(getBoundaryType("right-boundary")),
    boundaryTypeBottom_(getBoundaryType("bottom-boundary"))
    {
  initializeValuesFromFile();
    }


RealType Scenarios::CheckpointScenario::getWaterHeight(RealType x, RealType y) const {
  int scaledX     = int(round(((x - boundaries_[0]) / dx_) - 0.5));
  int scaledY     = int(round(((y - boundaries_[2]) / dy_) - 0.5));

  //rounding might create indices which are out of bounds
  if (scaledX < 0)
    scaledX = 0;
  else if (scaledX > nx_ - 1)
    scaledX = nx_ - 1;
  if (scaledY < 0)
    scaledY = 0;
  else if (scaledY > ny_ - 1)
    scaledY = ny_ - 1;
  return h_[scaledX][scaledY];
}

RealType Scenarios::CheckpointScenario::getBathymetry(RealType x, RealType y) const {
  int scaledX     = int(round(((x - boundaries_[0]) / dx_) - 0.5));
  int scaledY     = int(round(((y - boundaries_[2]) / dy_) - 0.5));

  //rounding might create indices which are out of bounds
  if (scaledX < 0)
    scaledX = 0;
  else if (scaledX > nx_ - 1)
    scaledX = nx_ - 1;
  if (scaledY < 0)
    scaledY = 0;
  else if (scaledY > ny_ - 1)
    scaledY = ny_ - 1;
  return b_[scaledX][scaledY];
}

RealType Scenarios::CheckpointScenario::getHu(RealType x, RealType y) const{
  int scaledX     = int(round(((x - boundaries_[0]) / dx_) - 0.5));
  int scaledY     = int(round(((y - boundaries_[2]) / dy_) - 0.5));

  //rounding might create indices which are out of bounds
  if (scaledX < 0)
    scaledX = 0;
  else if (scaledX > nx_ - 1)
    scaledX = nx_ - 1;
  if (scaledY < 0)
    scaledY = 0;
  else if (scaledY > ny_ - 1)
    scaledY = ny_ - 1;
  return hu_[scaledX][scaledY];
}

RealType Scenarios::CheckpointScenario::getHv(RealType x, RealType y) const{
  int scaledX     = int(round(((x - boundaries_[0]) / dx_) - 0.5));
  int scaledY     = int(round(((y - boundaries_[2]) / dy_) - 0.5));

  //rounding might create indices which are out of bounds
  if (scaledX < 0)
    scaledX = 0;
  else if (scaledX > nx_ - 1)
    scaledX = nx_ - 1;
  if (scaledY < 0)
    scaledY = 0;
  else if (scaledY > ny_ - 1)
    scaledY = ny_ - 1;
  return hv_[scaledX][scaledY];
}

double Scenarios::CheckpointScenario::getEndSimulationTime() const { return simulationEndTime_; }

BoundaryType Scenarios::CheckpointScenario::getBoundaryType([[maybe_unused]] BoundaryEdge edge) const {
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

RealType Scenarios::CheckpointScenario::getBoundaryPos(BoundaryEdge edge) const {
  if (edge == BoundaryEdge::Left) {
    return boundaries_[0];
  } else if (edge == BoundaryEdge::Right) {
    return boundaries_[1];
  } else if (edge == BoundaryEdge::Bottom) {
    return boundaries_[2];
  } else {
    return boundaries_[3];
  }
}


void Scenarios::CheckpointScenario::initializeValuesFromFile() {
  NcFile bathymetryFile(filename_, NcFile::read);
  NcVar h = bathymetryFile.getVar("h");
  NcVar hu = bathymetryFile.getVar("hu");
  NcVar hv = bathymetryFile.getVar("hv");
  NcVar b = bathymetryFile.getVar("b");
  //???? Not sure tho
  assert(int(h.getDim(2).getSize()) == nx_);
  assert(int(h.getDim(1).getSize()) == ny_);
  assert(int(hu.getDim(2).getSize()) == nx_);
  assert(int(hu.getDim(1).getSize()) == ny_);
  assert(int(hv.getDim(2).getSize()) == nx_);
  assert(int(hv.getDim(1).getSize()) == ny_);
  assert(int(b.getDim(1).getSize()) == nx_);
  assert(int(b.getDim(0).getSize()) == ny_);

  // Initialization of bathymetry values in b_
  for (int j = 0; j < ny_; j++) {
    for (int i = 0; i < nx_; i++) {
      RealType tem;
      b.getVar(std::vector<size_t>{static_cast<unsigned long>(j), static_cast<unsigned long>(i)}, &tem);
      b_[i][j] = tem;
    }
  }
  // Initialization of height values in h_
  for (int j = 0; j < ny_; j++) {
    for (int i = 0; i < nx_; i++) {
      RealType tem;
      h.getVar(std::vector<size_t>{static_cast<unsigned long>(nTime_-1), static_cast<unsigned long>(j), static_cast<unsigned long>(i)}, &tem);
      h_[i][j] = tem;
    }
  }
  // Initialization of momentum in x direction values in hu_
  for (int j = 0; j < ny_; j++) {
    for (int i = 0; i < nx_; i++) {
      RealType tem;
      hu.getVar(std::vector<size_t>{static_cast<unsigned long>(nTime_-1), static_cast<unsigned long>(j), static_cast<unsigned long>(i)}, &tem);
      hu_[i][j] = tem;
    }
  }
  // Initialization of momentum in y direction values in hv_
  for (int j = 0; j < ny_; j++) {
    for (int i = 0; i < nx_; i++) {
      RealType tem;
      hv.getVar(std::vector<size_t>{static_cast<unsigned long>(nTime_-1), static_cast<unsigned long>(j), static_cast<unsigned long>(i)}, &tem);
      hv_[i][j] = tem;
    }
  }
}

int Scenarios::CheckpointScenario::getAttributeSize(const std::string& filename, const std::string& attribute) {
  NcFile file(filename, NcFile::read);
  NcVar  attr = file.getVar(attribute);
  return int(attr.getDim(0).getSize());
}

RealType Scenarios::CheckpointScenario::getLowerBound(const std::string& filename, const std::string& attribute) {
    NcFile file(filename, NcFile::read);
    NcVar attr = file.getVar(attribute);
    RealType res;
    attr.getVar(std::vector<size_t>{0}, &res);
    return res - 0.5 * calculateDelta(filename, attribute);
}

RealType Scenarios::CheckpointScenario::getLastValue(const std::string& filename, const std::string& attribute) {
    NcFile file(filename, NcFile::read);
    NcVar attr = file.getVar(attribute);
    size_t maxIndex = attr.getDim(0).getSize() - 1;
    RealType res;
    attr.getVar(std::vector<size_t>{maxIndex}, &res);
    return res;
}

RealType Scenarios::CheckpointScenario::getUpperBound(const std::string& filename, const std::string& attribute) {
  NcFile file(filename, NcFile::read);
  NcVar attr = file.getVar(attribute);
  size_t maxIndex = attr.getDim(0).getSize() - 1;
  RealType res;
  attr.getVar(std::vector<size_t>{maxIndex}, &res);
  return res + calculateDelta(filename, attribute) * 0.5;
}

RealType Scenarios::CheckpointScenario::calculateDelta(std::string filename, std::string attributeName) {
  NcFile file(filename, NcFile::read);
  NcVar attr = file.getVar(attributeName);
  RealType val_1, val_2;
  attr.getVar(std::vector<size_t>{0}, &val_1);
  attr.getVar(std::vector<size_t>{1}, &val_2);
  return val_2 - val_1;
}



BoundaryType Scenarios::CheckpointScenario::stringToBoundaryType(std::string& str){
    auto res = BoundaryType::Outflow;

  if(str == "Outflow"){
    res = BoundaryType::Outflow;
  }else if(str == "Wall"){
    res = BoundaryType::Wall;
  }else if(str == "Inflow"){
    res = BoundaryType::Inflow;
  }else if(str == "Connect"){
    res = BoundaryType::Connect;
  }else if(str == "Passive"){
    res = BoundaryType::Passive;
  }else{
    res = BoundaryType::Outflow;
  }

  return res;
}

double Scenarios::CheckpointScenario::fetchSimulationEndTime(){
    NcFile file(filename_, NcFile::read);
    auto att = file.getAtt("simulation-endtime");
    std::string res;
    att.getValues(res);
    return std::stod(res);
}

int Scenarios::CheckpointScenario::fetchTotalCheckpoints(){
    NcFile file(filename_, NcFile::read);
    auto att = file.getAtt("total-checkpoints");
    std::string res;
    att.getValues(res);
    return std::stoi(res);
}

/*int Scenarios::CheckpointScenario::calculateCurrentCheckpoints(){
    NcFile file(filename_, NcFile::read);
    auto att = file.getAtt("current-checkpoints");
    std::string res;
    att.getValues(res);
    return std::stoi(res);
}*/

BoundaryType Scenarios::CheckpointScenario::getBoundaryType(std::string boundary){
    NcFile file(filename_, NcFile::read);
    auto att = file.getAtt(boundary);
    std::string res;
    att.getValues(res);
    return stringToBoundaryType(res);
}


int Scenarios::CheckpointScenario::getTotalCheckpoints(){
    return totalCheckpoints_;
}

/*int Scenarios::CheckpointScenario::getCurrentCheckpoints(){
    return currentCheckpoints_;
}*/

double Scenarios::CheckpointScenario::getCurrentTime(){
    return currentTime_;
}

int Scenarios::CheckpointScenario::getCurrentTimestep(){
    return nTime_;
}

RealType Scenarios::CheckpointScenario::getCellSizeX(){
    return dx_;
}

RealType Scenarios::CheckpointScenario::getCellSizeY(){
    return dy_;
}

int Scenarios::CheckpointScenario::getNumberOfCellsX(){
    return nx_;
}

int Scenarios::CheckpointScenario::getNumberOfCellsY(){
    return ny_;
}


