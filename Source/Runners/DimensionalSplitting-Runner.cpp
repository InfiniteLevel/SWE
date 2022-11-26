#include <cstring>
#include <fenv.h>

#include "Blocks/DimensionalSplittingBlock.hpp"
#include "Scenarios/BathymetryDamBreakScenario.hpp"
#include "Scenarios/RadialDamBreakScenario.hpp"
#include "Scenarios/ArtificialTsunamiScenario.hpp"
#include "Scenarios/TsunamiScenario.hpp"
#include "Tools/Args.hpp"
#include "Tools/Logger.hpp"
#include "Tools/RealType.hpp"
#include "Writers/VTKWriter.hpp"

int main(int argc, char** argv) {
  // Triggers signals on floating point errors, i.e. prohibits quiet NaNs and alike.
  feenableexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW);

  Tools::Logger::logger.printWelcomeMessage();

  // Parse command line parameters
  Tools::Args args;
  args.addOption("grid-size-x", 'x', "Number of cells in x direction");
  args.addOption("grid-size-y", 'y', "Number of cells in y direction");
  args.addOption("bathymetry", 'b', "Path to the .nc file containing bathymetry values for custom scenario");
  args.addOption("displacement", 'd', "Path to the .nc file containing displacement values for custom scenario");
  args.addOption("output-basepath", 'o', "Output base file name");
  args.addOption("number-of-checkpoints", 'n', "Number of checkpoints to write output files");

  Tools::Args::Result ret = args.parse(argc, argv);

  switch (ret) {
  case Tools::Args::Result::Error:
    return EXIT_FAILURE;
  case Tools::Args::Result::Help:
    return EXIT_SUCCESS;
  default:
    break;
  }

  int         numberOfGridCellsX  = args.getArgument<int>("grid-size-x", 16);
  int         numberOfGridCellsY  = args.getArgument<int>("grid-size-y", 16);
  std::string baseName            = args.getArgument<std::string>("output-basepath", "SWE");
  std::string bathymetry          = args.getArgument<std::string>("bathymetry", "");
  std::string displacement        = args.getArgument<std::string>("displacement", "");
  int         numberOfCheckPoints = args.getArgument<int>(
    "number-of-checkpoints", 20
  ); //! Number of checkpoints for visualization (at each checkpoint in time, an output file is written).

  // Scenario
  Scenarios::TsunamiScenario scenario = Scenarios::TsunamiScenario{bathymetry, displacement, 1, BoundaryType::Wall};

  // Compute the size of a single cell
  RealType cellSizeX = (scenario.getBoundaryPos(BoundaryEdge::Right) - scenario.getBoundaryPos(BoundaryEdge::Left))
                       / numberOfGridCellsX;
  RealType cellSizeY = (scenario.getBoundaryPos(BoundaryEdge::Top) - scenario.getBoundaryPos(BoundaryEdge::Bottom))
                       / numberOfGridCellsY;

  auto splitBlock = Blocks::DimensionalSplitting(numberOfGridCellsX, numberOfGridCellsY, cellSizeX, cellSizeY);

  RealType originX = scenario.getBoundaryPos(BoundaryEdge::Left);
  RealType originY = scenario.getBoundaryPos(BoundaryEdge::Bottom);
  splitBlock.initialiseScenario(originX, originY, scenario, false);

  // Get the final simulation time from the scenario
  double endSimulationTime = scenario.getEndSimulationTime();

  // Checkpoints when output files are written
  double* checkPoints = new double[numberOfCheckPoints + 1];

  // Compute the checkpoints in time
  for (int cp = 0; cp <= numberOfCheckPoints; cp++) {
    checkPoints[cp] = cp * (endSimulationTime / numberOfCheckPoints);
  }
  Writers::BoundarySize boundarySize = {{1, 1, 1, 1}};

  auto writer = Writers::Writer::createWriterInstance(
    baseName,
    splitBlock.getBathymetry(),
    boundarySize,
    numberOfGridCellsX,
    numberOfGridCellsY,
    cellSizeX,
    cellSizeY,
    0,
    0,
    originX,
    originY,
    0
  );

  Tools::Logger::logger.printStartMessage();
  writer->writeTimeStep(splitBlock.getWaterHeight(), splitBlock.getDischargeHu(), splitBlock.getDischargeHv(), 0.0);

  double simulationTime = 0.0;
  // Loop over checkpoints
  for (int cp = 1; cp <= numberOfCheckPoints; cp++) {
    while (simulationTime < checkPoints[cp]) {
      splitBlock.setGhostLayer();
      splitBlock.computeNumericalFluxes();

      RealType maxTimeStep = splitBlock.getMaxTimeStep();
      splitBlock.updateUnknowns(maxTimeStep);
      simulationTime += maxTimeStep;
      Tools::Logger::logger.printSimulationTime(
        simulationTime, "Simulation with dt " + std::to_string(maxTimeStep) + " at time"
      );
    }

    Tools::Logger::logger.printOutputTime(simulationTime);
    writer->writeTimeStep(
      splitBlock.getWaterHeight(), splitBlock.getDischargeHu(), splitBlock.getDischargeHv(), simulationTime
    );
  }

  delete[] checkPoints;
  return EXIT_SUCCESS;
}
