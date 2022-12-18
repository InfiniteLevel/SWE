/**
 * @file
 * This file is part of SWE.
 *
 * @author Alexander Breuer (breuera AT in.tum.de, http://www5.in.tum.de/wiki/index.php/Dipl.-Math._Alexander_Breuer)
 * @author Sebastian Rettenberger (rettenbs AT in.tum.de,
 * http://www5.in.tum.de/wiki/index.php/Sebastian_Rettenberger,_M.Sc.)
 *
 * @section LICENSE
 *
 * SWE is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * SWE is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with SWE.  If not, see <http://www.gnu.org/licenses/>.
 *
 *
 * @section DESCRIPTION
 *
 * A writer for the netCDF-format: http://www.unidata.ucar.edu/software/netcdf/
 */

#include "NetCDFWriter.hpp"
#ifdef ENABLE_NETCDF

#include <cassert>
#include <cmath>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>
#ifdef ENABLE_MPI
#include <mpi.h>
#ifndef MPI_INCLUDED
#define MPI_INCLUDED
#define MPI_INCLUDED_NETCDF
#endif
#endif
#include <netcdf.h>
#include <Tools/netCDFIO.hpp>
#ifdef MPI_INCLUDED_NETCDF
#undef MPI_INCLUDED
#undef MPI_INCLUDED_NETCDF
#endif

void Writers::NetCDFWriter::ncPutAttText(int varid, const char* name, const char* value) {
  nc_put_att_text(dataFile_, varid, name, strlen(value), value);
}

std::string Writers::NetCDFWriter::boundaryTypeToString(BoundaryType boundaryType){
      if(boundaryType == BoundaryType::Outflow){
        return "Outflow";
      }
      if(boundaryType == BoundaryType::Wall){
        return "Wall";
      }
      if(boundaryType == BoundaryType::Inflow){
        return "Inflow";
      }
      if(boundaryType == BoundaryType::Connect){
        return "Connect";
      }
      if(boundaryType == BoundaryType::Passive){
        return "Passive";
      }
    }

Writers::NetCDFWriter::NetCDFWriter(
  const std::string&              baseName,
  const Tools::Float2D<RealType>& bathymetry,
  const BoundarySize&             boundarySize,
  int                             nX,
  int                             nY,
  RealType                        dX,
  RealType                        dY,
  RealType                        originX,
  RealType                        originY,
  unsigned int                    scaler,
  unsigned int                    flush
):
  Writer(baseName + ".nc", bathymetry, boundarySize, int(ceil(RealType(nX)/RealType(scaler))), int(ceil(RealType(nY)/RealType(scaler)))),
  computationNX_(nX),
  computationNY_(nY),
  scaler_(scaler),
  flush_(flush) {
  int status = -1;

  // Create a netCDF-file, an existing file will be replaced
  status = nc_create(fileName_.c_str(), NC_NETCDF4, &dataFile_);

  // Check if the netCDF-file creation constructor succeeded.
  if (status != NC_NOERR) {
    assert(false);
    return;
  }

#ifndef NDEBUG
  std::cout << "   *** Writers::NetCDFWriter::NetCDFWriter" << std::endl;
  std::cout << "     created/replaced: " << fileName_ << std::endl;
  std::cout << "     computational dimensions(nx, ny): " << nX << ", " << nY << std::endl;
  std::cout << "     computational cell width(dx, dy): " << dX << ", " << dY << std::endl;
  if (scaler_ != 1) {
    std::cout << "     output downscaled by a factor of " << scaler << std::endl;
    std::cout << "     output dimensions(nx, ny): " << nX_ << ", " << nY_ << std::endl;
  }
  std::cout << "     origin(x, y): " << originX << ", " << originY << std::endl;
#endif

  // Dimensions
  int l_timeDim, l_xDim, l_yDim, l_computationXDim, l_computationYDim;
  nc_def_dim(dataFile_, "time", NC_UNLIMITED, &l_timeDim);
  nc_def_dim(dataFile_, "x", nX_, &l_xDim);
  nc_def_dim(dataFile_, "y", nY_, &l_yDim);
  nc_def_dim(dataFile_, "computationX", computationNX_, &l_computationXDim);
  nc_def_dim(dataFile_, "computationY", computationNY_, &l_computationYDim);

  // Variables (TODO: add rest of CF-1.5)
  int l_xVar, l_yVar, l_computationXVar, l_computationYVar;

  nc_def_var(dataFile_, "time", NC_FLOAT, 1, &l_timeDim, &timeVar_);
  ncPutAttText(timeVar_, "long_name", "Time");
  ncPutAttText(
    timeVar_, "units", "seconds since simulation start"
  ); // The word "since" is important for the ParaView reader

  nc_def_var(dataFile_, "x", NC_FLOAT, 1, &l_xDim, &l_xVar);
  nc_def_var(dataFile_, "y", NC_FLOAT, 1, &l_yDim, &l_yVar);

  // Variables, fastest changing index is on the right (C syntax), will be mirrored by the library
  int dims[] = {l_timeDim, l_yDim, l_xDim};
  int computationDims[] = {l_computationYDim, l_computationXDim};
  nc_def_var(dataFile_, "h", NC_FLOAT, 3, dims, &hVar_);
  nc_def_var(dataFile_, "hu", NC_FLOAT, 3, dims, &huVar_);
  nc_def_var(dataFile_, "hv", NC_FLOAT, 3, dims, &hvVar_);
  nc_def_var(dataFile_, "b", NC_FLOAT, 2, &dims[1], &bVar_);
  nc_def_var(dataFile_, "computation_h", NC_FLOAT, 2, computationDims, &computationHVar_);
  nc_def_var(dataFile_, "computation_hu", NC_FLOAT, 2, computationDims, &computationHUVar_);
  nc_def_var(dataFile_, "computation_hv", NC_FLOAT, 2, computationDims, &computationHVVar_);
  nc_def_var(dataFile_, "computation_b", NC_FLOAT, 2, computationDims, &computationBVar_);

  // Set attributes to match CF-1.5 convention
  ncPutAttText(NC_GLOBAL, "Conventions", "CF-1.5");
  ncPutAttText(NC_GLOBAL, "title", "Computed tsunami solution");
  ncPutAttText(NC_GLOBAL, "history", "SWE");
  ncPutAttText(
    NC_GLOBAL,
    "institution",
    "Technische Universitaet Muenchen, Department of Informatics, Chair of Scientific Computing"
  );
  ncPutAttText(NC_GLOBAL, "source", "Bathymetry and displacement data.");
  ncPutAttText(NC_GLOBAL, "references", "http://www5.in.tum.de/SWE");
  ncPutAttText(
    NC_GLOBAL,
    "comment",
    "SWE is free software and licensed under the GNU General Public License. Remark: In general this does not hold for "
    "the used input data."
  );
  dX = dX * scaler_;
  dY = dY * scaler_;

  // Setup grid size
  float gridPosition = originX + (float).5 * dX;
  for (size_t i = 0; i < nX_; i++) {
    nc_put_var1_float(dataFile_, l_xVar, &i, &gridPosition);

    gridPosition += dX;
  }

  gridPosition = originY + (float).5 * dY;
  for (size_t j = 0; j < nY_; j++) {
    nc_put_var1_float(dataFile_, l_yVar, &j, &gridPosition);

    gridPosition += dY;
  }
}

Writers::NetCDFWriter::NetCDFWriter(
  const std::string&              filename,
  const Tools::Float2D<RealType>& bathymetry,
  int                             timestep,
  const BoundarySize&             boundarySize,
  int                             nX,
  int                             nY,
  RealType                        dX,
  RealType                        dY,
  RealType                        originX,
  RealType                        originY,
  unsigned int                    flush
):Writer(filename, bathymetry, boundarySize,
         int(ceil(RealType(nX)/RealType(std::stoi(netCDFIO::getAttribute(filename, "scaler"))))),
         int(ceil(RealType(nY)/RealType(std::stoi(netCDFIO::getAttribute(filename, "scaler")))))),
  computationNX_(std::stoi(netCDFIO::getAttribute(filename, "computation-nX"))),
  computationNY_(std::stoi(netCDFIO::getAttribute(filename, "computation-nY"))),
  scaler_(std::stoi(netCDFIO::getAttribute(filename, "scaler"))),
  flush_(flush)
{
  timeStep_ = timestep;
  int status = -1;
  // Create a netCDF-file, an existing file will be replaced
  status = nc_open(fileName_.c_str(), NC_WRITE, &dataFile_);

  // Check if the netCDF-file creation constructor succeeded.
  if (status != NC_NOERR) {
    assert(false);
    return;
  }

#ifndef NDEBUG
  std::cout << "   *** Writers::NetCDFWriter::NetCDFWriter" << std::endl;
  std::cout << "     opened: " << fileName_ << std::endl;
  std::cout << "     dimensions(nx, ny): " << nX << ", " << nY << std::endl;
  std::cout << "     cell width(dx, dy): " << dX << ", " << dY << std::endl;
  std::cout << "     origin(x, y): " << originX << ", " << originY << std::endl;
#endif

  // Dimensions
  int l_timeDim, l_xDim, l_yDim;
  
  nc_inq_dimid(dataFile_,"time",&l_timeDim);
  nc_inq_dimid(dataFile_,"x",&l_xDim);
  nc_inq_dimid(dataFile_,"y",&l_yDim);

  // Variables (TODO: add rest of CF-1.5)
  int l_xVar, l_yVar;

  nc_inq_varid(dataFile_, "time", &timeVar_);
  nc_inq_varid(dataFile_, "x", &l_xVar);
  nc_inq_varid(dataFile_, "y", &l_yVar);

  // Variables, fastest changing index is on the right (C syntax), will be mirrored by the library
  int dims[] = {l_timeDim, l_yDim, l_xDim};

  nc_inq_varid(dataFile_,"h", &hVar_);
  nc_inq_varid(dataFile_,"hu", &huVar_);
  nc_inq_varid(dataFile_,"hv", &hvVar_);
  nc_inq_varid(dataFile_,"b", &bVar_);
  nc_inq_varid(dataFile_, "computation_h",&computationHVar_);
  nc_inq_varid(dataFile_, "computation_hu",&computationHUVar_);
  nc_inq_varid(dataFile_, "computation_hv",&computationHVVar_);
  nc_inq_varid(dataFile_, "computation_b",&computationBVar_);
}

Writers::NetCDFWriter::~NetCDFWriter() { nc_close(dataFile_); }

void Writers::NetCDFWriter::writeVarTimeDependent(const Tools::Float2D<RealType>& matrix, int ncVariable) {
  // Write column wise, necessary to get rid of the boundary
  // Storage in Float2D is column wise
  // Read carefully, the dimensions are confusing
  std::size_t start[] = {static_cast<std::size_t>(timeStep_), 0, 0};
  std::size_t count[] = {1, static_cast<std::size_t>(nY_), 1};
  for (unsigned int col = 0; col < nX_; col++) {
    start[2] = col; // Select column (dim "x")
    nc_put_vara_double(
      dataFile_,
      ncVariable,
      start,
      count,
      &matrix[col + boundarySize_[0]][boundarySize_[2]]
    ); // Write column
  }
}

void Writers::NetCDFWriter::writeVarTimeIndependent(const Tools::Float2D<RealType>& matrix, int ncVariable, bool downscaled) {
  // Write column wise, necessary to get rid of the boundary
  // Storage in Float2D is column wise
  // Read carefully, the dimensions are confusing
  int xLimit = downscaled ? nX_ : computationNX_;
  int yLimit = downscaled ? nY_ : computationNY_;
  std::size_t start[] = {0, 0};
  std::size_t count[] = {static_cast<std::size_t>(yLimit), 1};
  for (unsigned int col = 0; col < xLimit; col++) {
    start[1] = col; // Select column (dim "x")
    nc_put_vara_double(
      dataFile_,
      ncVariable,
      start,
      count,
      &matrix[col + boundarySize_[0]][boundarySize_[2]]
    ); // Write column
  }
}

void Writers::NetCDFWriter::downscaleMatrix(const Tools::Float2D<RealType>& inputMatrix, Tools::Float2D<RealType>& outputMatrix) {
  for (unsigned int x = 0; x < nX_; x++) {
    for (unsigned int y = 0; y < nY_; y++) {

      RealType averageValue = 0;
      unsigned int numberOfValues = 0;
      for (unsigned int i = 1; i <= scaler_; i++) {
        for (unsigned int j = 1; j <= scaler_; j++) {
          // at the edges, we might have fewer values than scaler_^2 since there may be rounding errors
          if (x * scaler_ + i <= computationNX_ && y * scaler_ + j <= computationNY_) {
           averageValue += inputMatrix[x * scaler_ + i][y * scaler_ + j];
           numberOfValues++;
          }
        }
      }
      averageValue = numberOfValues > 0 ? averageValue / numberOfValues : 0;

      outputMatrix[x+1][y+1] = averageValue;
    }
  }
}

void Writers::NetCDFWriter::writeTimeStep(
  const Tools::Float2D<RealType>& h, const Tools::Float2D<RealType>& hu, const Tools::Float2D<RealType>& hv, double time
) {
  Tools::Float2D<RealType> downscaledMatrix(nX_ + 2, nY_ + 2); //only used if downscaling is utilized

  if (timeStep_ == 0) {
    // Write the bathymetry in computational dimensions and in downscaled dimensions if applicable
      writeVarTimeIndependent(bathymetry_, computationBVar_, false);
      if (scaler_ > 1) {
        downscaleMatrix(bathymetry_, downscaledMatrix);
        writeVarTimeIndependent(downscaledMatrix, bVar_, true);
      } else {
        writeVarTimeIndependent(bathymetry_, bVar_, false);
      }
  }
  // Write time
  std::size_t timeStep = timeStep_;
  nc_put_var1_double(dataFile_, timeVar_, &timeStep, &time);

  // (over)write values for restarting from checkpoint. These values are not downscaled to enable
  // seamless restart of simulation
  //writeVarTimeIndependent(h, computationHVar_, false);
  //writeVarTimeIndependent(hu, computationHUVar_, false);
  //writeVarTimeIndependent(hv, computationHVVar_, false);

  if (scaler_ > 1) {
    // Write water height
    downscaleMatrix(h, downscaledMatrix);
    writeVarTimeDependent(downscaledMatrix, hVar_);

    // Write momentum in x-direction
    downscaleMatrix(hu, downscaledMatrix);
    writeVarTimeDependent(downscaledMatrix, huVar_);

    // Write momentum in y-direction
    downscaleMatrix(hv, downscaledMatrix);
    writeVarTimeDependent(downscaledMatrix, hvVar_);
  } else {
    // Write water height
    writeVarTimeDependent(h, hVar_);

    // Write momentum in x-direction
    writeVarTimeDependent(hu, huVar_);

    // Write momentum in y-direction
    writeVarTimeDependent(hv, hvVar_);
  }

  // Increment timeStep for next call
  timeStep_++;

  if (flush_ > 0 && timeStep_ % flush_ == 0) {
    nc_sync(dataFile_);
  }
}
void Writers::NetCDFWriter::writeCheckpointVariablesStatic(BoundaryType left, BoundaryType top, BoundaryType right, BoundaryType bottom, int totalCheckpoints, double simulationEndTime, RealType dX, RealType dY, RealType originX, RealType originY){
  ncPutAttText(NC_GLOBAL, "left-boundary", boundaryTypeToString(left).c_str());
  ncPutAttText(NC_GLOBAL, "top-boundary", boundaryTypeToString(top).c_str());
  ncPutAttText(NC_GLOBAL, "right-boundary", boundaryTypeToString(right).c_str());
  ncPutAttText(NC_GLOBAL, "bottom-boundary", boundaryTypeToString(bottom).c_str());
  std::string totalCheckpointsString = std::to_string(totalCheckpoints);
  std::string simulationEndTimeString = std::to_string(simulationEndTime);
  ncPutAttText(NC_GLOBAL, "total-checkpoints", totalCheckpointsString.c_str());
  ncPutAttText(NC_GLOBAL, "simulation-endtime", simulationEndTimeString.c_str());
  ncPutAttText(NC_GLOBAL, "computation-nX", std::to_string(computationNX_).c_str());
  ncPutAttText(NC_GLOBAL, "computation-nY", std::to_string(computationNY_).c_str());
  ncPutAttText(NC_GLOBAL, "computation-dX", std::to_string(dX).c_str());
  ncPutAttText(NC_GLOBAL, "computation-dY", std::to_string(dY).c_str());
  ncPutAttText(NC_GLOBAL, "originX", std::to_string(originX).c_str());
  ncPutAttText(NC_GLOBAL, "originY", std::to_string(originY).c_str());
  ncPutAttText(NC_GLOBAL, "scaler", std::to_string(scaler_).c_str());
}

/*void Writers::NetCDFWriter::writeCurrentCheckpoints(int currentCheckpoints){
  std::string currentCheckpointsString = std::to_string(currentCheckpoints);
  ncPutAttText(NC_GLOBAL, "current-checkpoints", currentCheckpointsString.c_str());
}*/

void Writers::NetCDFWriter::forceSync(){
  nc_sync(dataFile_);
}

#endif
