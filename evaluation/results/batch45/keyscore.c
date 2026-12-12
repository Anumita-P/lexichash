/* Per strand-labelled read pair: per-mask grades from stored sketches, scores, and level aggregates.
   usage: keyscore sketches.txt n rc(0|1) m outprefix */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
static inline int pl(uint64_t x){ return x ? (__builtin_clzll(x) >> 1) : 32; }
int main(int argc, char **argv){
  if(argc<6){fprintf(stderr,"usage\n");return 1;}
  const char *sk=argv[1]; long n=atol(argv[2]); int rc=atoi(argv[3]); int m=atoi(argv[4]); const char *out=argv[5];
  long R = rc?2*n:n;
  uint64_t *S = malloc(sizeof(uint64_t)*R*m);
  FILE *f=fopen(sk,"r"); if(!f){perror(sk);return 1;}
  char *line=NULL; size_t cap=0; long r=0;
  while(getline(&line,&cap,f)>0 && r<R){ char *p=strchr(line,':'); if(!p) continue; p++;
    for(int k=0;k<m;k++){ char *e; S[r*m+k]=strtoull(p,&e,10); p=e; } r++; }
  fclose(f); if(r!=R){fprintf(stderr,"rows %ld != %ld\n",r,R);return 1;}
  double w01[512], w002[512], c01[513], c002[513];
  for(int i=0;i<512;i++){ w01[i]= i<100? pow(0.9,i):0; w002[i]= i<500? pow(0.98,i):0; }
  c01[0]=c002[0]=0; for(int i=0;i<512;i++){c01[i+1]=c01[i]+w01[i]; c002[i+1]=c002[i]+w002[i];}
  char fn[4096]; sprintf(fn,"%s_keys.bin",out); FILE *fo=fopen(fn,"wb");
  unsigned long long Dagg[33]={0},Kagg[33]={0},Eagg[33]={0};
  unsigned long long *Em = calloc((size_t)m*33,sizeof(unsigned long long));
  int ns = rc?2:1;
  int hist[33];
  for(long i=0;i<n;i++) for(long j=i+1;j<n;j++) for(int s=0;s<ns;s++){
    memset(hist,0,sizeof hist);
    const uint64_t *a1,*a2,*b1=0,*b2=0;
    if(s==0){ a1=S+i*m; a2=S+j*m; if(rc){ b1=S+(i+n)*m; b2=S+(j+n)*m; } }
    else { a1=S+i*m; a2=S+(j+n)*m; b1=S+(i+n)*m; b2=S+j*m; }
    for(int k=0;k<m;k++){
      int y1=pl(a1[k]^a2[k]); int g=y1, h=-1;
      if(rc){ int y2=pl(b1[k]^b2[k]); if(y2>y1){g=y2;h=y1;} else h=y2; }
      hist[g]++; Kagg[g]++; Eagg[g]++; Em[(size_t)k*33+g]++;
      if(h>=0){ Eagg[h]++; Em[(size_t)k*33+h]++; }
    }
    int maxy=32; while(maxy>0 && hist[maxy]==0) maxy--;
    double mt=0, e01=0, e002=0, cnt=0, lik=0; int rank=0; int left100=100;
    for(int g=32; g>=0; g--){ int c=hist[g]; if(!c) continue;
      int t = c<left100? c:left100; if(t>0){ mt += (double)g*t; left100-=t; }
      e01 += g*(c01[rank+c]-c01[rank]); e002 += g*(c002[rank+c]-c002[rank]); rank+=c;
      if(g>=14) cnt+=c; lik += c*pow(4.0, g>14? g-14:0); }
    float rec[6]={(float)maxy,(float)e01,(float)(mt/100.0),(float)e002,(float)cnt,(float)lik};
    fwrite(rec,sizeof(float),6,fo); Dagg[maxy]++;
  }
  fclose(fo);
  sprintf(fn,"%s_agg.txt",out); FILE *fa=fopen(fn,"w");
  fprintf(fa,"level\tD_exact\tK_exact\tE_exact\n");
  for(int g=0;g<=32;g++) fprintf(fa,"%d\t%llu\t%llu\t%llu\n",g,Dagg[g],Kagg[g],Eagg[g]);
  fclose(fa);
  sprintf(fn,"%s_emask.bin",out); FILE *fe=fopen(fn,"wb"); fwrite(Em,sizeof(unsigned long long),(size_t)m*33,fe); fclose(fe);
  return 0;
}
