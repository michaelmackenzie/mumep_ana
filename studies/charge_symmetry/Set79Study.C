// Set 79 ("e-: Test ID set", 2026-10-08) cut study: one tree entry per downstream e+- candidate with a bit per failed
// cut, so overall/momentum-dependent and N-1 efficiencies can be formed per event offline. The cut definitions are
// copied from ConvAna::ProcessEvent (base_test_id + the set 79 block); keep them in sync if that block changes.
#include "Mu2eEvtAna/inc/ConvAna.hh"
#include "TTree.h"

namespace Mu2eEvtAna {
  class Set79Study : public ConvAna {
  public:
    enum { kTrig = 0, kUpstream79, kMultiTrk79, kSTBound, kSTInter79, kOPA, kTSDA, kTQ, kECl, kPID79,
           kT0Err79, kTanDip, kD079, kNAct, kMom, kTime, kCRV79, kNCuts };

    Set79Study(int verbose = 0) : ConvAna(verbose) { evaluate_mvas_ = 0; } // set 79 uses the ntuple MVA branches only

    void BookHistograms(TDirectory* dir) override {
      ConvAna::BookHistograms(dir);
      dir->cd();
      t_ = new TTree("set79", "Set 79 candidates");
      t_->Branch("run"    , &run_   ); t_->Branch("subrun", &subrun_); t_->Branch("event", &event_);
      t_->Branch("ientry" , &ientry_); // per-process event counter, (run, subrun, event, ientry) identify the event
      t_->Branch("charge" , &q_     ); t_->Branch("fail"  , &fail_  );
      t_->Branch("p"      , &p_     ); t_->Branch("t0"    , &t0_    );
      t_->Branch("trkqual", &tq_    ); t_->Branch("pid"   , &pid_   ); t_->Branch("ecl"  , &ecl_  );
      t_->Branch("t0err"  , &terr_  ); t_->Branch("tandip", &tdip_  ); t_->Branch("d0"   , &d0_   );
      t_->Branch("nactive", &nact_  ); t_->Branch("nst"   , &nst_   ); t_->Branch("mcpfront", &mcpf_);
      t_->Branch("mcpdg"  , &mcpdg_ ); // PDG of the track's leading MC particle
      t_->Branch("pgen"   , &pgen_  ); t_->Branch("tgen"  , &tgen_  ); // primary (mcrel = 0) start p, t; -1 if not found
      t_->Branch("weight" , &wt_    );
    }

    bool ProcessEvent() override {
      ValidateTracks();
      SetEventWeight();
      ++ientry_;
      run_ = evt_.run_; subrun_ = evt_.subrun_; event_ = evt_.event_; wt_ = evt_.weight_;
      pgen_ = -1.f; tgen_ = -1.f;
      for(int i = 0; i < evt_.nsimps_; ++i) {
        if(simps_[i].mcrel_ != 0) continue;
        pgen_ = simps_[i].mom_start_.P();
        tgen_ = simps_[i].pos_start_.t();
        break;
      }
      const bool triggered = trigger_.FiredAPR() || trigger_.FiredCPR();

      for(int itrk = 0; itrk < evt_.ntracks_; ++itrk) {
        track_ = &tracks_[itrk];
        // Candidate preselection, as in ConvAna::ProcessEvent
        if(!track_->IsGood()) continue;
        if(track_->PFront() <= 0.) continue;
        if(std::abs(track_->FitPDG()) != 11) continue;
        if(track_->PZFront() <= 0.f) continue;

        bool multi_trk(true), upstream_veto(true);
        for(int i = 0; i < evt_.ntracks_; ++i) {
          if(i == itrk) continue;
          const auto alt_trk = &tracks_[i];
          if(!alt_trk->IsGood()) continue;
          if(alt_trk->PZFront() < 0.f) {
            const float dt = track_->TFront() - alt_trk->TFront();
            upstream_veto &= dt < 40.f || dt > 110.f;
          }
          const bool alt_ele = std::abs(alt_trk->FitPDG()) == 11 && alt_trk->PZFront() > 0.f;
          if(alt_ele) {
            const float dt = track_->TFront() - alt_trk->TFront();
            multi_trk &= std::fabs(dt) > 150.;
          }
        }

        unsigned f = 0;
        auto set = [&](int bit, bool pass) { if(!pass) f |= (1u << bit); };
        set(kTrig      , triggered);
        set(kUpstream79, upstream_veto);
        set(kMultiTrk79, multi_trk);
        set(kSTBound   , track_->STBoundary());
        set(kSTInter79 , track_->NSTInter() > 0);
        set(kOPA       , track_->OPAInter() == 0);
        set(kTSDA      , track_->TSDAInter() == 0);
        set(kTQ        , track_->TrkQual() > 0.145);
        set(kECl       , track_->ECluster() > 0.);
        set(kPID79     , track_->PID() > 0.574);
        set(kT0Err79   , track_->TErrMiddle() < 0.81);
        set(kTanDip    , track_->TanDipFront() > 0.56 && track_->TanDipFront() < 0.8787);
        set(kD079      , track_->D0Front() > -60. && track_->D0Front() < 94.);
        set(kNAct      , track_->NActive() >= 17);
        set(kMom       , track_->PFront() > 100. && track_->PFront() < 110.);
        set(kTime      , is_offspill_ || (track_->TFront() > 540. && track_->TFront() < 1650.));
        set(kCRV79     , !track_->ID(2).CheckBit(kCRV)); // the set 79 signal region (no +1000 CRV offset)

        q_ = track_->Charge(); fail_ = f;
        p_ = track_->PFront(); t0_ = track_->TFront();
        tq_ = track_->TrkQual(); pid_ = track_->PID(); ecl_ = track_->ECluster();
        terr_ = track_->TErrMiddle(); tdip_ = track_->TanDipFront(); d0_ = track_->D0Front();
        nact_ = track_->NActive(); nst_ = track_->NSTInter(); mcpf_ = track_->MCPFront(); mcpdg_ = track_->MCPDG();
        t_->Fill();
      }
      return true;
    }

    void EndJob() override {} // skip the ConvAna cut-flow printout

    TTree* t_ = nullptr;
    Int_t run_ = 0, subrun_ = 0, event_ = 0, q_ = 0, nact_ = 0, nst_ = 0, mcpdg_ = 0;
    Long64_t ientry_ = 0;
    UInt_t fail_ = 0;
    Float_t p_ = 0, t0_ = 0, tq_ = 0, pid_ = 0, ecl_ = 0, terr_ = 0, tdip_ = 0, d0_ = 0, mcpf_ = 0, pgen_ = 0, tgen_ = 0, wt_ = 0;
  };
}
