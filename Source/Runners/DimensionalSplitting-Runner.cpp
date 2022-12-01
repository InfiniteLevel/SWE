#include <cstring>
#include <fenv.h>

#include "Blocks/DimensionalSplittingBlock.hpp"
#include "Scenarios/BathymetryDamBreakScenario.hpp"
#include "Scenarios/RadialDamBreakScenario.hpp"
#include "Scenarios/ArtificialTsunamiScenario.hpp"
#include "Scenarios/TsunamiScenario.hpp"
#include "Scenarios/CheckpointScenario.hpp"
#include "Tools/Args.hpp"
#include "Tools/Logger.hpp"
#include "Tools/RealType.hpp"
#include "Writers/VTKWriter.hpp"
#include "Writers/NetCDFWriter.hpp"
#include "Writers/Writer.hpp"

constexpr int SYNC_EVERY = 0;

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
  args.addOption("simulation-endtime", 't', "Time in seconds the simulation includes");
  args.addOption("boundary-conditions", 'c', "Boundary-Conditions for the edges of the scenario, must be one of the following: Outflow, Wall, Inflow, Connect, Passive; Only supported for Tsunami Scenario");
  args.addOption("boundary-condition-left", 'l', "Boundary-Condition for the left wall, overrides the boundary-conditions flag's value, must be one of the following: Outflow, Wall, Inflow, Connect, Passive; Only supported for Tsunami Scenario");
  args.addOption("boundary-condition-top", 'u', "Boundary-Condition for the top wall, overrides the boundary-conditions flag's value, must be one of the following: Outflow, Wall, Inflow, Connect, Passive; Only supported for Tsunami Scenario");
  args.addOption("boundary-condition-right", 'r', "Boundary-Condition for the right wall, overrides the boundary-conditions flag's value, must be one of the following: Outflow, Wall, Inflow, Connect, Passive; Only supported for Tsunami Scenario");
  args.addOption("boundary-condition-bottom", 'g', "Boundary-Condition for the bottom wall, overrides the boundary-conditions flag's value, must be one of the following: Outflow, Wall, Inflow, Connect, Passive; Only supported for Tsunami Scenario");
  args.addOption("chekpoint-path", 'p', "Path of the checkpoint-file the scenario should use to start, if this option is active, all others are ignored and the arguments are taken from the checkpoint file");
  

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
  double        simulationEndTime  = args.getArgument<double>("simulation-endtime", 15);
  std::string   boundaryTypeString  = args.getArgument<std::string>("boundary-conditions", "Outflow");
  std::string   boundaryTypeLeftString    = args.getArgument<std::string>("boundary-condition-left", "");
  std::string   boundaryTypeTopString    = args.getArgument<std::string>("boundary-condition-top", "");
  std::string   boundaryTypeRightString    = args.getArgument<std::string>("boundary-condition-right", "");
  std::string   boundaryTypeBottomString    = args.getArgument<std::string>("boundary-condition-bottom", "");
  std::string   checkPointPath    = args.getArgument<std::string>("chekpoint-path", "");


  auto boundaryType = BoundaryType::Outflow;

  if(boundaryTypeString == "Outflow"){
    boundaryType = BoundaryType::Outflow;
  }else if(boundaryTypeString == "Wall"){
    boundaryType = BoundaryType::Wall;
  }else if(boundaryTypeString == "Inflow"){
    boundaryType = BoundaryType::Inflow;
  }else if(boundaryTypeString == "Connect"){
    boundaryType = BoundaryType::Connect;
  }else if(boundaryTypeString == "Passive"){
    boundaryType = BoundaryType::Passive;
  }else{
    std::cout << "Warning: boundary type specified does not exist, using default type Outflow\n";
  }

  auto boundaryTypeLeft = BoundaryType::Outflow;
  if(boundaryTypeLeftString.empty()){
    boundaryTypeLeft = boundaryType;
  }else if(boundaryTypeLeftString == "Outflow"){
    boundaryTypeLeft = BoundaryType::Outflow;
  }else if(boundaryTypeLeftString == "Wall"){
    boundaryTypeLeft = BoundaryType::Wall;
  }else if(boundaryTypeLeftString == "Inflow"){
    boundaryTypeLeft = BoundaryType::Inflow;
  }else if(boundaryTypeLeftString == "Connect"){
    boundaryTypeLeft = BoundaryType::Connect;
  }else if(boundaryTypeLeftString == "Passive"){
    boundaryTypeLeft = BoundaryType::Passive;
  }else{
    std::cout << "Warning: boundary type specified for the left boundary does not exist, using default type Outflow\n";
  }

  auto boundaryTypeRight = BoundaryType::Outflow;

  if(boundaryTypeRightString.empty()){
    boundaryTypeRight = boundaryType;
  }else if(boundaryTypeRightString == "Outflow"){
    boundaryTypeRight = BoundaryType::Outflow;
  }else if(boundaryTypeRightString == "Wall"){
    boundaryTypeRight = BoundaryType::Wall;
  }else if(boundaryTypeRightString == "Inflow"){
    boundaryTypeRight = BoundaryType::Inflow;
  }else if(boundaryTypeRightString == "Connect"){
    boundaryTypeRight = BoundaryType::Connect;
  }else if(boundaryTypeRightString == "Passive"){
    boundaryTypeRight = BoundaryType::Passive;
  }else{
    std::cout << "Warning: boundary type specified for the right boundary does not exist, using default type Outflow\n";
  }

  auto boundaryTypeTop = BoundaryType::Outflow;

  if(boundaryTypeTopString.empty()){
    boundaryTypeTop = boundaryType;
  }else if(boundaryTypeTopString == "Outflow"){
    boundaryTypeTop = BoundaryType::Outflow;
  }else if(boundaryTypeTopString == "Wall"){
    boundaryTypeTop = BoundaryType::Wall;
  }else if(boundaryTypeTopString == "Inflow"){
    boundaryTypeTop = BoundaryType::Inflow;
  }else if(boundaryTypeTopString == "Connect"){
    boundaryTypeTop = BoundaryType::Connect;
  }else if(boundaryTypeTopString == "Passive"){
    boundaryTypeTop = BoundaryType::Passive;
  }else{
    std::cout << "Warning: boundary type specified for the top boundary does not exist, using default type Outflow\n";
  }

  auto boundaryTypeBottom = BoundaryType::Outflow;

  if(boundaryTypeBottomString.empty()){
    boundaryTypeBottom = boundaryType;
  }else if(boundaryTypeBottomString == "Outflow"){
    boundaryTypeBottom = BoundaryType::Outflow;
  }else if(boundaryTypeBottomString == "Wall"){
    boundaryTypeBottom = BoundaryType::Wall;
  }else if(boundaryTypeBottomString == "Inflow"){
    boundaryTypeBottom = BoundaryType::Inflow;
  }else if(boundaryTypeBottomString == "Connect"){
    boundaryTypeBottom = BoundaryType::Connect;
  }else if(boundaryTypeBottomString == "Passive"){
    boundaryTypeBottom = BoundaryType::Passive;
  }else{
    std::cout << "Warning: boundary type specified for the bottom boundary does not exist, using default type Outflow\n";
  }

  if(checkPointPath.empty()){
    // Scenario
    Scenarios::TsunamiScenario scenario = Scenarios::TsunamiScenario{bathymetry, displacement, simulationEndTime, boundaryTypeLeft, boundaryTypeTop, boundaryTypeRight, boundaryTypeBottom};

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


    auto writer= Writers::NetCDFWriter(baseName, 
      splitBlock.getBathymetry(), 
      boundarySize,
      numberOfGridCellsX,
      numberOfGridCellsY,
      cellSizeX,
      cellSizeY,
      originX,
      originY,
      0);

    Tools::Logger::logger.printStartMessage();
    writer.writeTimeStep(splitBlock.getWaterHeight(), splitBlock.getDischargeHu(), splitBlock.getDischargeHv(), 0.0);
    writer.writeCheckpointVariablesStatic(scenario.getBoundaryType(BoundaryEdge::Left),
    scenario.getBoundaryType(BoundaryEdge::Top),
    scenario.getBoundaryType(BoundaryEdge::Right),
    scenario.getBoundaryType(BoundaryEdge::Bottom), 
    numberOfCheckPoints+1,
    endSimulationTime);
    double simulationTime = 0.0;
    int sync_counter = 0;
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
      writer.writeTimeStep(
        splitBlock.getWaterHeight(), splitBlock.getDischargeHu(), splitBlock.getDischargeHv(), simulationTime
      );

      //force the writer to sync every SYNC_EVERY iterations
      if(sync_counter == SYNC_EVERY){
        writer.forceSync();
        sync_counter = 0;
      }else{
        ++sync_counter;
      }
    }

    delete[] checkPoints;
  }else{
    //Scenario
    Scenarios::CheckpointScenario scenario = Scenarios::CheckpointScenario{checkPointPath};
    // Compute the size of a single cell
    RealType cellSizeX = scenario.getCellSizeX();
    RealType cellSizeY = scenario.getCellSizeY();
    numberOfGridCellsX = scenario.getNumberOfCellsX();
    numberOfGridCellsY = scenario.getNumberOfCellsY();

    auto splitBlock = Blocks::DimensionalSplitting(numberOfGridCellsX, numberOfGridCellsY, cellSizeX, cellSizeY);
    RealType originX = scenario.getBoundaryPos(BoundaryEdge::Left);
    RealType originY = scenario.getBoundaryPos(BoundaryEdge::Bottom);
    splitBlock.initialiseScenarioFromCheckpoint(originX, originY, scenario, false);

    // Get the final simulation time from the scenario
    double endSimulationTime = scenario.getEndSimulationTime();


    // Checkpoints when output files are written
    double* checkPoints = new double[scenario.getTotalCheckpoints()];

    numberOfCheckPoints = scenario.getTotalCheckpoints() - 1;
    // Compute the checkpoints in time
    for (int cp = 0; cp <= numberOfCheckPoints; cp++) {
      checkPoints[cp] = cp * (endSimulationTime / numberOfCheckPoints);
    }
    Writers::BoundarySize boundarySize = {{1, 1, 1, 1}};

    //Switch this one out for a writer that appends to existing netcdf file
    auto writer= Writers::NetCDFWriter(checkPointPath,
                                        splitBlock.getBathymetry(),scenario.getCurrentTimestep(),
      boundarySize,
      numberOfGridCellsX,
      numberOfGridCellsY,
      cellSizeX,
      cellSizeY,
      originX,
      originY,
      0);

    Tools::Logger::logger.printStartMessage();
    //writer.writeTimeStep(splitBlock.getWaterHeight(), splitBlock.getDischargeHu(), splitBlock.getDischargeHv(), 0.0);
    double simulationTime = scenario.getCurrentTime();
    int sync_counter = 0;
    // Loop over checkpoints
    int cp{scenario.getCurrentTimestep()}; //maybe -1
    numberOfCheckPoints = scenario.getTotalCheckpoints();
    for (; cp <= numberOfCheckPoints; cp++) {
      std::cout << "cp: " << cp << ", checkPoints[cp]: " << checkPoints[cp] << std::endl;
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
      writer.writeTimeStep(
        splitBlock.getWaterHeight(), splitBlock.getDischargeHu(), splitBlock.getDischargeHv(), simulationTime
      );

      //force the writer to sync every SYNC_EVERY iterations
      if(sync_counter == SYNC_EVERY){
        writer.forceSync();
        sync_counter = 0;
      }else{
        ++sync_counter;
      }
    }

    delete[] checkPoints;
  }
  return EXIT_SUCCESS;
}
