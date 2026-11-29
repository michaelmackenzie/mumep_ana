// One analysis process over a file list: Set79Study (JIT-compiled) through the standard Mu2eEvtAna RunAnalyzer
#include "Mu2eEvtAna/scripts/functions.C"
#include "mumep_ana/studies/charge_symmetry/Set79Study.C"
int run_thread(TString list, TString name, Long64_t max_entries = 1000000000LL) {
  use_xrootd_ = true;
  auto ana = new Mu2eEvtAna::Set79Study(0);
  const int status = RunAnalyzer(ana, list, name, max_entries, 0, 1);
  printf("run_thread status = %i\n", status);
  return status;
}
