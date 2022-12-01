#pragma once
#include <iostream>

/**
 * Available types of boundary conditions
 */
enum BoundaryType { Outflow, Wall, Inflow, Connect, Passive };

/**
 * Attempts to parse string and return corresponding BoundaryType object. If none of the types are parsed correctly,
 * it will return defaultType.
 */
BoundaryType stringToBoundaryType(std::string str, BoundaryType defaultType);
