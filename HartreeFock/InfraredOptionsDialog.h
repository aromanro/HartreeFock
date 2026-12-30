#pragma once
#include "PropertyJob.h"

class CHartreeFockDoc;

bool EditInfraredOptions(CWnd* parent,HartreeFock::InfraredOptions& options,bool mp2Anharmonic,
                         HartreeFock::PropertyTask task,bool water);
void ConfigureInfraredJob(HartreeFock::PropertyJob& job,const HartreeFock::InfraredOptions& options,
                          CHartreeFockDoc& document,int basisIndex,int diffuseLayers);
