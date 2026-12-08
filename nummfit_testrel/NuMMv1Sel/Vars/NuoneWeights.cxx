#include "NuMMv1Sel/Vars/NuoneWeights.h"
#include "StandardRecord/Proxy/SRProxy.h"
#include "Utilities/func/MathUtil.h"

namespace nuonev1
{
  // Physical constants
  double M_e   = 0.51099895*pow(10,-3); /// electron mass [GeV]
  double PI    = TMath::Pi();
  double G_F   = 1.166379*pow(10,-5); /// Fermi constant from PDG [GeV^-2]
  double alpha = 0.00729735257; /// fine structure constant

  double StandardModelGenieXSec(double NuE, double ElE, int pdg);
  double StandardModelRadCorrXSec(double NuE, double ElE, int pdg);
  double MagneticMomentXSec(double NuE, double ElE, double NuMM);

  const ana::NuTruthWeight kRadCorrWgt_NT([](const caf::SRNeutrinoProxy* nu)
  {
    // Do nothing if it's not a true nu-on-e events
    if(nu->mode != 10005 && nu->mode != 5) return 1.;

    // get true energy of the electron
    double ElE = 0.;
    for(int i = 0; i < (int)nu->prim.size(); ++i){
      if( nu->prim[i].pdg == 11 ){
        ElE = nu->prim[i].p.E;
        break;
      }
    }
    double NuE = nu->E; ///< true neutrino energy

    // upper limit for electron kinetic energy
    if((ElE-M_e) > (2*pow(NuE,2)/(2*NuE + M_e))) return 1.;

    // final weight is a multiplication term to the SM cross section from GENIE
    return StandardModelRadCorrXSec(NuE,ElE,nu->pdg)/
           StandardModelGenieXSec(NuE,ElE,nu->pdg);
  });

  const ana::NuTruthWeight kNuMMWgt_NT([](const caf::SRNeutrinoProxy* nu)
  {
    /// Input neutrino magnetic moment (in units of bohr magneton)
    /// All other values of NuMM are a simple scaling of this value
    double NuMM = pow(10,-9);

    // Do nothing if it's not a true nu-on-e events
    if(nu->mode != 10005 && nu->mode != 5) return 0.;

    // get true energy of the electron
    double ElE = 0.;
    for(int i = 0; i < (int)nu->prim.size(); ++i){
      if( nu->prim[i].pdg == 11 ){
        ElE = nu->prim[i].p.E;
        break;
      }
    }
    double NuE = nu->E; ///< true neutrino energy

    // upper limit for electron kinetic energy
    if((ElE-M_e) > (2*pow(NuE,2)/(2*NuE + M_e))) return 0.;

    // final weight is a multiplication term to the SM cross section from GENIE
    return MagneticMomentXSec(NuE,ElE,NuMM)/
           StandardModelGenieXSec(NuE,ElE,nu->pdg);
  });

  double StandardModelGenieXSec(double NuE, double ElE, int pdg)
  {
    double SMXSec = 1.;

    /// Center of mass energy
    double s = 2*M_e*NuE + pow(M_e,2);

    /// Electron kinetic energy / neutrino energy
    double y = (ElE-M_e)/NuE;

    // First calculate the constant in front of the standard model (SM) term
    SMXSec *= pow(G_F,2)*s/PI;

    // Calculate the standard model interaction constants based on
    // type fo particle and chirality
    // Using the GENIE3 Weinberg angle = 0.501716712132
    double C_LL, C_LR;
    if (pdg == 14) {
      C_LL = -0.268705;
      C_LR =  0.231295;
    } else if (pdg == -14) {
      C_LL =  0.231295;
      C_LR = -0.268705;
    } else if (pdg == +12) {
      C_LL = 0.731295;
      C_LR = 0.231295;
    } else if (pdg == -12) {
      C_LL = 0.231295;
      C_LR = 0.731295;
    } else return 1.;

    SMXSec *= pow(C_LL,2) + pow(C_LR,2)*pow(1-y,2) -
              C_LL*C_LR*M_e*y/NuE;

    if(SMXSec > 0) return SMXSec;
    else return 1.;
  }

  double StandardModelRadCorrXSec(double NuE, double ElE, int pdg)
  {
    double RCXSec = 1.;

    /// Center of mass energy
    double s = 2*M_e*NuE + pow(M_e,2);

    /// Electron kinetic energy / neutrino energy
    double y = (ElE-M_e)/NuE;

    // First calculate the constant in front of the standard model (SM) term
    RCXSec *= pow(G_F,2)*s/PI;

    // Calculate the standard model interaction constants based on
    // type fo particle and chirality
    // Using the altered radiation correction values
    // See docdb:51372 and arXiv:1906.00111
    double C_LL, C_LR;
    if (pdg == 14) {
      C_LL = -0.2730;
      C_LR =  0.2334;
    } else if (pdg == -14) {
      C_LL =  0.2334;
      C_LR = -0.2730;
    } else if (pdg == +12) {
      C_LL = 0.7276;
      C_LR = 0.2334;
    } else if (pdg == -12) {
      C_LL = 0.2334;
      C_LR = 0.7276;
    } else return 1.;

    // Correction term for the radiative correction
    // Taken from the MINERvA paper arXiv:1906.00111
    // We are not calculating the X3 correction from the paper to lower the
    // computational costs, since this has only a negligible impact on the final
    // weight (due to M_e/NuE).
    double X1 = -2.*log(2.*y*NuE/M_e)/3. + pow(y,2)/24. - 5.*y/12. -
                pow(PI,2)/6. + 23./72.;
    double X2 = -2.*log(2.*y*NuE/M_e)/3. - pow(y,2)/(18.*pow(1-y,2)) -
                pow(PI,2)/6. - 2.*y/(9.*pow(1-y,2)) + 23./(72.*pow(1-y,2));

    RCXSec *= pow(C_LL,2)*(1+alpha*X1/PI) +
              pow(C_LR,2)*pow(1-y,2)*(1+alpha*X2/PI) -
              (C_LL*C_LR*M_e*y/NuE);

    if(RCXSec > 0) return RCXSec;
    else return 1.;
  }

  double MagneticMomentXSec(double NuE, double ElE, double NuMM)
  {
    double MMXSec = 1.;
    /// Electron kinetic energy / neutrino energy
    double y = (ElE-M_e)/NuE;
    // Calculate the constant in front of the magnetic moment (MM) term
    MMXSec *= PI*pow(alpha,2)*pow(NuMM,2) / pow(M_e,2);
    // Claculate the remaining terms
    MMXSec *= ((1/y) - 1);
    if(MMXSec > 0) return MMXSec;
    else return 0.;
  }
}
