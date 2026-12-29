#pragma once
#include <memory>
class CHartreeFockDoc;
class Options;
class Chart;
struct PropertySession;
Chart& PropertyChart(PropertySession&);
void ShowPropertyDialog(CHartreeFockDoc&,const Options&,const std::shared_ptr<PropertySession>&);
