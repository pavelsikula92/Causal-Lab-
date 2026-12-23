/* B4-O development (decides nothing): spherically symmetric oscillons of phi_tt = lap phi - V'(phi) in 3+1 continuum.
   u = r phi:  u_tt = u_rr - r V'(u/r).  Potentials: 0 sine-Gordon V' = sin(phi);
   1 family: V'(phi) = phi - phi^3/6 + c5 phi^5/120 (sine-Gordon to fifth order, c5 = 1) with c5 varied.
   Initial phi = A exp(-r^2/R0^2), at rest. Absorbing sponge beyond r_s. Output: core energy E(r<rc) and phi(0) over t.
   usage: osc_radial pot c5 A R0 tmax > out */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static int POT; static double C5;
static double Vp(double f){ if(POT==0) return sin(f); return f - f*f*f/6.0 + C5*f*f*f*f*f/120.0; }
static double V(double f){ if(POT==0) return 1.0-cos(f); return f*f/2 - f*f*f*f/24.0 + C5*pow(f,6)/720.0; }
int main(int argc,char**argv){
  POT=atoi(argv[1]); C5=atof(argv[2]); double A=atof(argv[3]), R0=atof(argv[4]), tmax=atof(argv[5]);
  double dr=0.05, dt=0.02, rmax=400, rs=250, rc=8.0; int N=(int)(rmax/dr)+1;
  double *u=calloc(N,8),*v=calloc(N,8),*a=calloc(N,8), *damp=calloc(N,8);
  for(int i=0;i<N;i++){ double r=i*dr; u[i]=r*A*exp(-r*r/(R0*R0)); v[i]=0; damp[i]= r>rs? 0.02*pow((r-rs)/(rmax-rs),2):0; }
  int nout=(int)(atof(argc>6?argv[6]:"5.0")/dt); long steps=(long)(tmax/dt);
  for(long s=0;s<=steps;s++){
    /* acceleration */
    for(int i=1;i<N-1;i++){ double r=i*dr; a[i]=(u[i+1]-2*u[i]+u[i-1])/(dr*dr) - r*Vp(u[i]/r); }
    a[0]=0; a[N-1]=0;
    if(s%nout==0){
      double E=0; for(int i=1;i<N-1;i++){ double r=i*dr; if(r>rc) break; double f=u[i]/r, fr=((u[i+1]/((i+1)*dr))-(u[i-1]/((i>1?(i-1)*dr:dr))))/(2*dr);
        double ft=v[i]/r; E+=4*M_PI*r*r*dr*(0.5*ft*ft+0.5*fr*fr+V(f)); }
      double f0=u[1]/dr; printf("%.2f %.6f %.6f\n", s*dt, E, f0);
    }
    /* velocity Verlet-like leapfrog */
    for(int i=1;i<N-1;i++){ v[i]+=dt*a[i]; v[i]*= (1.0-damp[i]); u[i]+=dt*v[i]; }
  }
  return 0;
}
