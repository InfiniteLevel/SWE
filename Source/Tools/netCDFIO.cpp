#include "netCDFIO.hpp"

using namespace netCDF;

int netCDFIO::getAttributeSize(const std::string& filename, const std::string& attribute) {
  NcFile file(filename, NcFile::read);
  NcVar  attr = file.getVar(attribute);
  return int(attr.getDim(0).getSize());
}

RealType netCDFIO::getFirstValue(const std::string& filename, const std::string& attribute) {
  NcFile file(filename, NcFile::read);
  NcVar attr = file.getVar(attribute);
  RealType res;
  attr.getVar(std::vector<size_t>{0}, &res);
  return res;
}

RealType netCDFIO::getLastValue(const std::string& filename, const std::string& attribute) {
  NcFile file(filename, NcFile::read);
  NcVar attr = file.getVar(attribute);
  size_t maxIndex = attr.getDim(0).getSize() - 1;
  RealType res;
  attr.getVar(std::vector<size_t>{maxIndex}, &res);
  return res;
}

std::string& netCDFIO::getAttribute(const std::string& filename, const std::string& attribute){
  NcFile file(filename, NcFile::read);
  auto att = file.getAtt(attribute);
  std::string res;
  att.getValues(res);
  return res;
}