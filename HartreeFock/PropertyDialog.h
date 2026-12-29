#pragma once
#include <memory>
class CHartreeFockDoc;
class Options;
struct PropertySession;
void ShowPropertyDialog(CHartreeFockDoc&,const Options&,std::shared_ptr<PropertySession>&);
