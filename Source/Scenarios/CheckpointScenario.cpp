#include "CheckpointScenario.hpp"

#include <cmath>
#include <cassert>
using namespace netCDF;
using namespace netCDFIO;

Scenarios::CheckpointScenario::CheckpointScenario(std::string &filename):
    Scenario(),
    filename_(filename),
    simulationEndTime_(fetchSimulationEndTime()),
    nx_(std::stoi(getAttribute(filename_, "computation-nX"))),
    ny_(std::stoi(getAttribute(filename_, "computation-nY"))),
    dx_(std::stod(getAttribute(filename_, "computation-dX"))),
    dy_(std::stod(getAttribute(filename_, "computation-dY"))),
    nTime_(getAttributeSize(filename_, "time")),
    totalCheckpoints_(fetchTotalCheckpoints()),
    currentTime_(getLastValue(filename_, "time")),
    b_(nx_, ny_),
    h_(nx_, ny_),
    hu_(nx_, ny_),
    hv_(nx_, ny_),
    boundaries_{
    std::stod(getAttribute(filename_, "originX")),
    std::stod(getAttribute(filename_, "originX")) + nx_ * dx_,
    std::stod(getAttribute(filename_, "originY")),
    std::stod(getAttribute(filename_, "originY")) + ny_ * dy_},
    boundaryTypeLeft_(stringToBoundaryType(getAttribute(filename_, "left-boundary"), BoundaryType::Outflow)),
    boundaryTypeTop_(stringToBoundaryType(getAttribute(filename_, "top-boundary"), BoundaryType::Outflow)),
    boundaryTypeRight_(stringToBoundaryType(getAttribute(filename_, "right-boundary"), BoundaryType::Outflow)),
    boundaryTypeBottom_(stringToBoundaryType(getAttribute(filename_, "bottom-boundary"), BoundaryType::Outflow))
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
  NcVar h = bathymetryFile.getVar("computation_h");
  NcVar hu = bathymetryFile.getVar("computation_hu");
  NcVar hv = bathymetryFile.getVar("computation_hv");
  NcVar b = bathymetryFile.getVar("computation_b");
  //???? Not sure tho
  /**
  assert(int(h.getDim(2).getSize()) == nx_);
  assert(int(h.getDim(1).getSize()) == ny_);
  assert(int(hu.getDim(2).getSize()) == nx_);
  assert(int(hu.getDim(1).getSize()) == ny_);
  assert(int(hv.getDim(2).getSize()) == nx_);
  assert(int(hv.getDim(1).getSize()) == ny_);
  assert(int(b.getDim(1).getSize()) == nx_);
  assert(int(b.getDim(0).getSize()) == ny_);*/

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
      h.getVar(std::vector<size_t>{static_cast<unsigned long>(j), static_cast<unsigned long>(i)}, &tem);
      h_[i][j] = tem;
    }
  }
  // Initialization of momentum in x direction values in hu_
  for (int j = 0; j < ny_; j++) {
    for (int i = 0; i < nx_; i++) {
      RealType tem;
      hu.getVar(std::vector<size_t>{static_cast<unsigned long>(j), static_cast<unsigned long>(i)}, &tem);
      hu_[i][j] = tem;
    }
  }
  // Initialization of momentum in y direction values in hv_
  for (int j = 0; j < ny_; j++) {
    for (int i = 0; i < nx_; i++) {
      RealType tem;
      hv.getVar(std::vector<size_t>{static_cast<unsigned long>(j), static_cast<unsigned long>(i)}, &tem);
      hv_[i][j] = tem;
    }
  }
}



/*int Scenarios::CheckpointScenario::calculateCurrentCheckpoints(){
    NcFile file(filename_, NcFile::read);
    auto att = file.getAtt("current-checkpoints");
    std::string res;
    att.getValues(res);
    return std::stoi(res);
}*/

int Scenarios::CheckpointScenario::getTotalCheckpoints() const{
    return totalCheckpoints_;
}

/*int Scenarios::CheckpointScenario::getCurrentCheckpoints(){
    return currentCheckpoints_;
}*/

double Scenarios::CheckpointScenario::getCurrentTime() const{
    return currentTime_;
}

int Scenarios::CheckpointScenario::getCurrentTimestep() const{
    return nTime_;
}

RealType Scenarios::CheckpointScenario::getCellSizeX() const{
    return dx_;
}

RealType Scenarios::CheckpointScenario::getCellSizeY() const{
    return dy_;
}

int Scenarios::CheckpointScenario::getNumberOfCellsX() const{
    return nx_;
}

int Scenarios::CheckpointScenario::getNumberOfCellsY() const{
    return ny_;
}
double Scenarios::CheckpointScenario::fetchSimulationEndTime() {
  std::string endtime = getAttribute(filename_, "simulation-endtime");
  return std::stod(endtime);
}
int Scenarios::CheckpointScenario::fetchTotalCheckpoints() {
  std::string checkpoints = getAttribute(filename_, "total-checkpoints");
  return std::stoi(checkpoints);
}
