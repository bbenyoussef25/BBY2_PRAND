// Orthographic voxel ray caster for a box of A x B x C voxels (uint8 labels, 0 = empty),
// index (a*B + b)*C + c; axes: a, b horizontal, c vertical.
// Output per pixel: label (uint8), hit face (0 none, 1..6 = -a,+a,-b,+b,-c,+c), ao count (uint8), depth (float32).
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static int NA, NB, NC; static unsigned char *V;
static inline int occ(int a, int b, int c){ if(a<0||b<0||c<0||a>=NA||b>=NB||c>=NC) return 0; return V[((size_t)a*NB+b)*NC+c] != 0; }
int main(int argc, char **argv){
  if(argc < 11){ fprintf(stderr, "vox2 in.raw A B C W H cx cy cz out.bin [scale]\n"); return 1; }
  NA=atoi(argv[2]); NB=atoi(argv[3]); NC=atoi(argv[4]); int W=atoi(argv[5]), H=atoi(argv[6]);
  double cam[3]={atof(argv[7]),atof(argv[8]),atof(argv[9])}; double scl = argc>11? atof(argv[11]) : 1.0;
  size_t n=(size_t)NA*NB*NC; V=malloc(n); FILE *f=fopen(argv[1],"rb"); if(fread(V,1,n,f)!=n) return 2; fclose(f);
  double cl=sqrt(cam[0]*cam[0]+cam[1]*cam[1]+cam[2]*cam[2]); for(int i=0;i<3;i++) cam[i]/=cl;
  double d[3]={-cam[0],-cam[1],-cam[2]}, up0[3]={0,0,1};
  double r[3]={d[1]*up0[2]-d[2]*up0[1], d[2]*up0[0]-d[0]*up0[2], d[0]*up0[1]-d[1]*up0[0]};
  double rl=sqrt(r[0]*r[0]+r[1]*r[1]+r[2]*r[2]); for(int i=0;i<3;i++) r[i]/=rl;
  double u[3]={r[1]*d[2]-r[2]*d[1], r[2]*d[0]-r[0]*d[2], r[0]*d[1]-r[1]*d[0]};
  double ctr[3]={NA/2.0,NB/2.0,NC/2.0}, Nmax=fmax(NA,fmax(NB,NC));
  double S=Nmax*0.75*scl/(W/2.0), far=4.0*Nmax;
  unsigned char *lab=calloc((size_t)W*H,1), *face=calloc((size_t)W*H,1), *ao=calloc((size_t)W*H,1); float *dep=malloc((size_t)W*H*4);
  int Nd[3]={NA,NB,NC};
  for(int py=0;py<H;py++) for(int px=0;px<W;px++){
    size_t pi=(size_t)py*W+px; dep[pi]=1e30f;
    double a=(px+0.5-W/2.0)*S, b=(H/2.0-(py+0.5))*S, o[3];
    for(int i=0;i<3;i++) o[i]=ctr[i]+a*r[i]+b*u[i]-far*d[i];
    double t0=-1e30,t1=1e30; int ent=0;
    for(int i=0;i<3;i++){ double ta=(0-o[i])/d[i], tb=(Nd[i]-o[i])/d[i]; if(ta>tb){double s=ta;ta=tb;tb=s;} if(ta>t0){t0=ta;ent=i;} if(tb<t1)t1=tb; }
    if(t0>=t1) continue;
    double t=t0+1e-9, p[3]; int v[3],st[3]; double tm[3],td[3]; int lastax=ent;
    for(int i=0;i<3;i++){ p[i]=o[i]+t*d[i]; v[i]=(int)floor(p[i]); if(v[i]<0)v[i]=0; if(v[i]>=Nd[i])v[i]=Nd[i]-1;
      st[i]=d[i]>0?1:-1; double nb=d[i]>0? v[i]+1 : v[i]; tm[i]=t+(nb-p[i])/d[i]; td[i]=fabs(1.0/d[i]); }
    while(v[0]>=0&&v[1]>=0&&v[2]>=0&&v[0]<NA&&v[1]<NB&&v[2]<NC){
      unsigned char L=V[((size_t)v[0]*NB+v[1])*NC+v[2]];
      if(L){
        int ax=lastax; lab[pi]=L; face[pi]=ax*2+(st[ax]>0?0:1)+1; dep[pi]=(float)t;
        int nrm[3]={0,0,0}; nrm[ax]=-st[ax]; int e[3]={v[0]+nrm[0],v[1]+nrm[1],v[2]+nrm[2]}, cnt=0;
        for(int a2=-1;a2<=1;a2++) for(int b2=-1;b2<=1;b2++){ if(!a2&&!b2) continue; int q[3]={e[0],e[1],e[2]}, k=0;
          for(int i=0;i<3;i++){ if(i==ax) continue; q[i]+=(k==0?a2:b2); k++; } cnt+=occ(q[0],q[1],q[2]); }
        ao[pi]=cnt; break;
      }
      int ax= tm[0]<tm[1] ? (tm[0]<tm[2]?0:2) : (tm[1]<tm[2]?1:2);
      t=tm[ax]; v[ax]+=st[ax]; tm[ax]+=td[ax]; lastax=ax;
    }
  }
  FILE *g=fopen(argv[10],"wb"); fwrite(lab,1,(size_t)W*H,g); fwrite(face,1,(size_t)W*H,g); fwrite(ao,1,(size_t)W*H,g); fwrite(dep,4,(size_t)W*H,g); fclose(g);
  printf("%.9f %.9f %.9f %.9f %.9f %.9f %.9f %.9f %.9f %.9f\n", r[0],r[1],r[2],u[0],u[1],u[2],d[0],d[1],d[2],S);
  return 0;
}
