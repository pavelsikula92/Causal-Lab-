/* B4-O development: radially symmetric sine-Gordon oscillons in 2+1: phi_tt = phi_rr + phi_r/r - sin phi.
   usage: osc_radial2d A R0 tmax dtout */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(int argc,char**argv){
  double A=atof(argv[1]),R0=atof(argv[2]),tmax=atof(argv[3]),dto=atof(argv[4]);
  double dr=0.05,dt=0.02,rmax=300,rs=200,rc=8; int N=(int)(rmax/dr)+1;
  double *p=calloc(N,8),*v=calloc(N,8),*a=calloc(N,8),*dmp=calloc(N,8);
  for(int i=0;i<N;i++){double r=(i+0.5)*dr; p[i]=A*exp(-r*r/(R0*R0)); dmp[i]=r>rs?0.02*pow((r-rs)/(rmax-rs),2):0;}
  long steps=(long)(tmax/dt); int no=(int)(dto/dt);
  for(long s=0;s<=steps;s++){
    for(int i=0;i<N-1;i++){double r=(i+0.5)*dr; double pm=i>0?p[i-1]:p[0];
      double rp=r+0.5*dr, rm=r-0.5*dr; a[i]=(rp*(p[i+1]-p[i])-rm*(p[i]-pm))/(r*dr*dr)-sin(p[i]);}
    a[N-1]=0;
    if(s%no==0){double E=0; for(int i=0;i<N-1;i++){double r=(i+0.5)*dr; if(r>rc)break; double pr=(p[i+1]-p[i])/dr;
        E+=2*M_PI*r*dr*(0.5*v[i]*v[i]+0.5*pr*pr+1-cos(p[i]));} printf("%.2f %.5f %.5f\n",s*dt,E,p[0]);}
    for(int i=0;i<N-1;i++){v[i]+=dt*a[i]; v[i]*=(1-dmp[i]); p[i]+=dt*v[i];}
  }
}
