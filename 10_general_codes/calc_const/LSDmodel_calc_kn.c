#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int main(void) {


double ed;
double ro_p;
double h_p;
double r_p;
double gg;
double tcn;

double m_eff;
double v0;




double kn, etan, psi, omega0,omega;
double beta, delta_max, delta_ave;
double non_nu,non_omega, non_beta,non_delta_max, non_tcn, non_delta_ave;

// // // ed=1.0;
// // // ro_p=1.5;
// // // r_p=0.125;
// // // h_p=r_p*4;
// // // gg=981;


ed=0.01;
ro_p=2.6e3;
r_p=1.0e-3;
h_p=r_p*4;
gg=9.81;
// tcn=2.5e-5;
tcn=1.0e-5;
// tcn=1.0e-2;



m_eff=r_p*r_p*M_PI*ro_p;
// v0=10.0;

v0=pow(2*gg*h_p,0.5);
v0=2.74e-2;


// // // ed=0.3;
// // // ro_p=2.6e4;
// // // r_p=1.0e-3;
// // // h_p=r_p*4;
// // // gg=9.81;
// // // tcn=350*1.0e-5;
// // // // tcn=1.0e-2;
// // // m_eff=r_p*r_p*M_PI*ro_p;
// // // v0=pow(2*gg*h_p,0.5);
// // // v0=2.74e-2;

kn=m_eff/pow(tcn,2)*(log(ed)*log(ed)+M_PI*M_PI);
etan=-2*pow(m_eff*kn,0.5)*log(ed)/pow(log(ed)*log(ed)+M_PI*M_PI,0.5);

psi=etan/2/m_eff;
omega0=pow(kn/m_eff,0.5);
omega=pow(omega0*omega0-psi*psi,0.5);

if (ed==1){
	beta=1.0e+99;
	delta_max=v0/omega0;
	delta_ave=2*v0/M_PI/omega0;
} else{
	beta=M_PI/log(ed);
	delta_max=v0/omega0*exp(-atan(beta)/beta);
	delta_ave=v0/M_PI/omega0*(-beta/(pow(1+beta*beta,0.5)))*(1+exp(M_PI/beta));
}
non_nu=psi/omega0;
non_omega=pow(1-non_nu*non_nu,0.5);

if(ed==1){
	non_beta=1.0e+99;
	non_delta_max=1.0;
	non_tcn=M_PI;
	non_delta_ave=2/M_PI;
} else {
	non_beta=-non_omega/non_nu;
	non_delta_max=exp(-atan(non_beta)/non_beta);
	non_tcn=M_PI*pow(1+1/non_beta/non_beta,0.5);
	non_delta_ave=1/M_PI*(-non_beta/pow(1+non_beta*non_beta,0.5))*(1+exp(M_PI/non_beta));
}


    // ====== ここから出力部分 ======
    printf("=== Input Parameters ===\n");
    printf("ed          = %e\n", ed);
    printf("ro_p        = %e\n", ro_p);
    printf("r_p         = %e\n", r_p);
    printf("h_p         = %e\n", h_p);
    printf("gg          = %e\n", gg);
    printf("tcn         = %e\n", tcn);

    printf("\n=== Derived Quantities ===\n");
    printf("m_eff       = %e\n", m_eff);
    printf("v0          = %e\n", v0);

    printf("\n=== Contact Model Parameters ===\n");
    printf("kn          = %e\n", kn);
    printf("etan        = %e\n", etan);
    printf("psi         = %e\n", psi);
    printf("omega0      = %e\n", omega0);
    printf("omega       = %e\n", omega);

    printf("\n=== Collision Dynamics ===\n");
    printf("beta        = %e\n", beta);
    printf("delta_max   = %e\n", delta_max);
    printf("delta_ave   = %e\n", delta_ave);

    printf("\n=== Non-dimensional Parameters ===\n");
    printf("non_nu        = %e\n", non_nu);
    printf("non_omega     = %e\n", non_omega);
    printf("non_beta      = %e\n", non_beta);
    printf("non_delta_max = %e\n", non_delta_max);
    printf("non_tcn       = %e\n", non_tcn);
    printf("non_delta_ave = %e\n", non_delta_ave);

    return 0;
}

