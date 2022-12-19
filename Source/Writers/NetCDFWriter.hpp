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

#pragma once

#include "Writer.hpp"
#include "BoundaryType.hpp"
#include <string>

namespace Writers {
#ifdef ENABLE_NETCDF
  class NetCDFWriter: public Writer {
  private:
    int dataFile_;

    int timeVar_, hVar_, huVar_, hvVar_, bVar_;
    int computationHVar_, computationHUVar_, computationHVVar_, computationBVar_, computationNX_, computationNY_; //for checkpointing downscaled simulations
    unsigned int scaler_;

    /** Flush after every x write operation? */
    unsigned int flush_;

    /**
     * Writes time dependent data to a netCDF-file (-> constructor) with respect to the boundary sizes.
     *
     * boundarySize[0] == left
     * boundarySize[1] == right
     * boundarySize[2] == bottom
     * boundarySize[3] == top
     *
     * @param matrix array which contains time dependent data.
     * @param boundarySize size of the boundaries.
     * @param ncVariable time dependent netCDF-variable to which the output is written to.
     */
    void writeVarTimeDependent(const Tools::Float2D<RealType>& matrix, int ncVariable);

    /**
     * Write time independent data to a netCDF-file (-> constructor) with respect to the boundary sizes.
     * Variable is time-independent
     * boundarySize[0] == left
     * boundarySize[1] == right
     * boundarySize[2] == bottom
     * boundarySize[3] == top
     *
     * @param matrix array which contains time independent data.
     * @param boundarySize size of the boundaries.
     * @param ncVariable time independent netCDF-variable to which the output is written to.
     * @param downscaled If true, it will write data only up to the border values specified by the scaler attribute of
     * NetCDFWriter, otherwise it will write for the whole computational domain
     */
    void writeVarTimeIndependent(const Tools::Float2D<RealType>& matrix, int ncVariable, bool downscaled = true);

    /**
     * This is a small wrapper for `nc_put_att_text` which automatically sets the length.
     */
    void ncPutAttText(int varid, const char* name, const char* value);

    std::string boundaryTypeToString(BoundaryType boundaryType);

    /**
     * Divides the inputMatrix into squares of size scale-factor * scale-factor and averages the values in each square
     * @param inputMatrix An input matrix with dimensions computational nX + 2 times computational nY + 2
     * @param outputMatrix A scaled down output matrix with dimensions scaled nX + 2 times scaled nY + 2
     */
    void downscaleMatrix(const Tools::Float2D<RealType>& inputMatrix, Tools::Float2D<RealType>& outputMatrix);


  public:
    /**
     * Creates an instance of a NetCDFWriter that creates a new file and writes in it
     * @param fileName Path to the file that should be created. If it already exists, it will be overridden!
     * @param bathymetry 2D matrix of bathymetry that will be written into the file.
     * @param boundarySize
     * @param nX Number of cells in x-direction in the computational domain
     * @param nY Number of cells in y-direction in the computational domain
     * @param dX Size of cells in x-direction in the computational domain
     * @param dY Size of cells in y-direction in the computational domain
     * @param originX most left x-coordinate in the computational domain
     * @param originY most bottom y-coordinate in the computational domain
     * @param scaler scales down the output. This allows for computations in a higher resolution while keeping the size of output files comparatively small.
     * @param flush Can be used if changes shall not be written into the output file after every iteration
     */
    NetCDFWriter(
      const std::string&              fileName,
      const Tools::Float2D<RealType>& bathymetry,
      const BoundarySize&             boundarySize,
      int                             nX,
      int                             nY,
      RealType                        dX,
      RealType                        dY,
      RealType                        originX = 0.,
      RealType                        originY = 0.,
      unsigned int                    scaler = 1,
      unsigned int                    flush   = 0
    );
    /**
     * Constructor for creating a writer that appends to an existing NetCDF file, so for use in checkpointing
     * @param filename The filename that should be opened, so the checkpoint filename
     * @param boundarySize Same as regular constructor, size of the boundaries as BoundarySize data type
     * @param nX Number of cells in x direction
     * @param nY Number of cells in y direction
     * @param dX Size of cells in x direction
     * @param dY Size of cells in y direction
     * @param originX Base x coordinate
     * @param originY Base y coordinate
     * @param flush flush number to sync every flush iterations, won't forcefully sync on flush = 0
     */
    NetCDFWriter(
      const std::string&              filename,
      const Tools::Float2D<RealType>& bathymetry,
      int                             timestep,
      const BoundarySize&             boundarySize,
      int                             nX,
      int                             nY,
      RealType                        dX,
      RealType                        dY,
      RealType                        originX = 0.,
      RealType                        originY = 0.,
      unsigned int                    flush   = 0
      );

    ~NetCDFWriter() override;

    /**
     * Writes the unknwons to a netCDF-file (-> constructor) with respect to the boundary sizes.
     *
     * boundarySize[0] == left
     * boundarySize[1] == right
     * boundarySize[2] == bottom
     * boundarySize[3] == top
     *
     * @param h water heights at a given time step.
     * @param hu momentums in x-direction at a given time step.
     * @param hv momentums in y-direction at a given time step.
     * @param boundarySize size of the boundaries.
     * @param time simulation time of the time step.
     */
    void writeTimeStep(
      const Tools::Float2D<RealType>& h,
      const Tools::Float2D<RealType>& hu,
      const Tools::Float2D<RealType>& hv,
      double                          time
    ) override;

    /**
     * @brief Write variables needed for checkpointing into global attributes in the header of netcdf file, this function is only to be called once, as these variables don't change
     * 
     * @param left left boundary type
     * @param top top boundary type
     * @param right right boundary type
     * @param bottom bottom boundary type
     * @param totalCheckpoints total number of checkpoints supposed to be written
     * @param simulationEndTime end time for simulation in seconds
     * @param dX x distance between cells
     * @param dY y distance between cells
     * @param originX lower boundary of simulation area in x direction
     * @param originY lower boundary of simulation area in y direction
     */
    void writeCheckpointVariablesStatic(BoundaryType left, BoundaryType top, BoundaryType right, BoundaryType bottom, int totalCheckpoints, double simulationEndTime, RealType dX, RealType dY, RealType originX, RealType originY);



    /**
     * @brief Force the writer to sync the file with the disk to prevent files being in temporal memory cache when a crash occurs, maybe call every few iterations
     * 
     */
    void forceSync();
  };

#endif

} // namespace Writers
