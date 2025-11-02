/* beta = inverse temperature
 * prob[] = array of acceptance probabilities
 * s[] = lattice of spins with helical boundary conditions
 * L = constant edge length of lattice
 */

#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <cstdlib>

using namespace std;

#define L 80
#define N (L*L)
#define XNN 1
#define YNN L
#define EQST (L*L)
#define INTER (L*L)
//#define SAMS 1000
//#define p 0.1
#define BL "["
#define BR "]"

/* spins, original X, noisy spins, random register, active register, serial register,
   xav, xi */
int s[N], X[N], y[N], R[N]={0}, R1[N]={0}, SR[N], xav[N]={0}, xi[N];
/* scenarios A and B (vector A and B like SR) and their occurences */
vector<int> A, B; int NA=0, NB=0;
double prob[5];
double beta;
double p, p1; // p for noisy y, p1 for supervision (random and active)
double h;

double drandom()
{
  /* srand((unsigned int) time(NULL)); */    
  return ((double)rand()/(double)(RAND_MAX));
}

void initspin()
{
  int i;
  
  for (i = 0; i < N; i++) {
    if (drandom()<0.5) s[i] = -1;
    else s[i] = +1;
  }
}

void initialize()
{
  int i;
  for (i=2; i<5; i+=2) prob[i] = exp(-2*beta*i);
}

/* just ising */
void sweep1()
{
  int i,k;
  int nn,sum,delta;
  for (k=0; k<N; k++) {
    
    /* Choose a site */
    
    i = N*drandom();
    
    /* Calculate the sum of the neighbouring spins */
    
    if ((nn=i+XNN)>=N) nn -= N;
    sum = s[nn];
    if ((nn=i-XNN)<0) nn += N;
    sum += s[nn];
    if ((nn=i+YNN)>=N) nn -= N;
    sum += s[nn];
    if ((nn=i-YNN)<0) nn += N;
    sum += s[nn];
    
    /* Calculate the change in energy */
    
    delta = sum*s[i];
    
    /* Decide whether to flip spin */
    
    if (delta<=0) {
      s[i] = -s[i];
    } else if (drandom() <prob[delta]) {
      s[i] = -s[i];
    }
    
  }
}

/* with source, no supervision */
void sweep2()
{
  int i,k;
  int nn,sum,delta;
  for (k=0; k<N; k++) {
    
    /* choose a site */
    
    i = N*drandom();
    
    /* Calculate the sum of the neighbouring spins */
    
    if ((nn=i+XNN)>=N) nn -= N;
    sum = s[nn];
    if ((nn=i-XNN)<0) nn += N;
    sum += s[nn];
    if ((nn=i+YNN)>=N) nn -= N;
    sum += s[nn];
    if ((nn=i-YNN)<0) nn += N;
    sum += s[nn];
    
    /* Calculate the change in energy */
    
    delta = 2*beta*sum*s[i] + 2*h*s[i]*y[i];
    
    /* Decide whether to flip spin */
    
    if (delta<=0) {
      s[i] = -s[i];
    } else if (drandom() <exp(-delta)) {
      s[i] = -s[i];
    }
    
  }
}

/* with source, random supervision */
void sweep3()
{
  int i,k;
  int nn,sum,delta;
  for (k=0; k<N; k++) {
    
    /* Choose a site and spit it out if R[i] = 1 */
    do {
      i = N*drandom();
    } while (R[i] == 1);
    
    /* Calculate the sum of the neighbouring spins */
    
    if ((nn=i+XNN)>=N) nn -= N;
    sum = s[nn];
    if ((nn=i-XNN)<0) nn += N;
    sum += s[nn];
    if ((nn=i+YNN)>=N) nn -= N;
    sum += s[nn];
    if ((nn=i-YNN)<0) nn += N;
    sum += s[nn];
    
    /* Calculate the change in energy */
    
    delta = 2*beta*sum*s[i] + 2*h*s[i]*y[i];
    
    /* Decide whether to flip spin */
    
    if (delta<=0) {
      s[i] = -s[i];
    } else if (drandom() <exp(-delta)) {
      s[i] = -s[i];
    }
    
  }
}


/* with source, active supervision */
void sweep4()
{
  int i,k;
  int nn,sum,delta;
  for (k=0; k<N; k++) {
    
    /* Choose a site and spit it out if R1[i] = 1 */
    do {
      i = N*drandom();
    } while (R1[i] == 1);
    
    /* Calculate the sum of the neighbouring spins */
    
    if ((nn=i+XNN)>=N) nn -= N;
    sum = s[nn];
    if ((nn=i-XNN)<0) nn += N;
    sum += s[nn];
    if ((nn=i+YNN)>=N) nn -= N;
    sum += s[nn];
    if ((nn=i-YNN)<0) nn += N;
    sum += s[nn];
    
    /* Calculate the change in energy */
    
    delta = 2*beta*sum*s[i] + 2*h*s[i]*y[i];
    
    /* Decide whether to flip spin */
    
    if (delta<=0) {
      s[i] = -s[i];
    } else if (drandom() <exp(-delta)) {
      s[i] = -s[i];
    }
    
  }
}

int main(int argc, char *argv[])
{
  /* argv[1]: T (i.e. J), argv[2]: p, argv[3]: SAMS */
  
  int sw, i, j, SAMS, PV;
  string scenario=argv[5];
  ofstream outfile;
  string filename;
  string arg1=argv[1], arg2=argv[2], arg3=argv[3], arg4=argv[4], arg5=argv[5];
  filename = "actimgrecv_"+arg1+"_"+arg2+"_"+arg3+"_"+arg4+"_"+arg5+".json";
  
  outfile.open(filename.c_str());
  
  beta = 1.0/strtod(argv[1], NULL); /* T */
  p = strtod(argv[2], NULL); /* p */
  p1 = strtod(argv[3], NULL); /* p1 */
  SAMS = atoi(argv[4]); /* SAMS */
  scenario = argv[5]; /* 'A' or 'B' */
  PV = N*p1;
  for (i = 0; i < N; i++) SR[i] = i; /* SR */
  
  h = 0.5*log((1-p)/p);
  
  
  /* ++++++++++++++++ start ++++++++++++++++*/
  
  outfile << BL;
  
  /********* stage 1, various initializations *********/
  initialize();
  initspin();
  
  /* ising sweep1 */
  for (sw = 0; sw <2*EQST; sw++) {
    sweep1();
  }
  
  /* store s to X as original image */
  for (i = 0; i < N; i++) X[i] = s[i];
  
  /* noisy y */
  for (i = 0; i < N; i++) {
    if (drandom() < p) y[i] = -X[i];
    else y[i] = X[i];
  }
  
  /* obtain random positions of s */
  random_shuffle(SR, SR+N);
  for (i = 0; i < PV; i++) R[SR[i]] = 1;
  
  
  /********* stage 2: with source, without supervision *********/
  initspin();

  /* ising sweep2 to equilibrium */
  for (sw = 0; sw <2*EQST; sw++) {
    sweep2();
  }
  
  /* sampling */
  for (j = 0; j < SAMS; j++) {
    for (sw = 0; sw < INTER; sw++)
      sweep2();
	  
    outfile<< BL;
    for (i = 0; i < N; i++) {
      xav[i] += s[i];
      if (i != N-1) outfile << s[i] << ", ";
      else outfile << s[i];
    }
    outfile << BR <<", ";
  }
  
  /* xi_i */
  for (i = 0; i < N; i++) {
    if (xav[i]>0) xi[i] = +1;
    else if (xav[i] < 0) xi[i] = -1;
    else xi[i] = 0;
  }
  
  for (i = 0; i < N; i++) {
    if (xi[i]*y[i]==1) {A.push_back(i); NA++;}
    else if (xi[i]*y[i]==-1) {B.push_back(i); NB++;}
  }
  
  if (scenario == "A" && NA >= PV) {
    random_shuffle(A.begin(), A.end());
    for (i = 0; i < PV; i++) R1[A[i]] = 1;
  } else if (scenario == "B" && NB >= PV) {
    random_shuffle(B.begin(), B.end());
    for (i = 0; i < PV; i++) R1[B[i]] = 1;
  } else {
    outfile << "P'N = "<< PV << "NA = " << NA << 
    ", " << "NB = " << NB << endl;
    outfile.close();
    cout << "Error, can't be done!\n";
    return 1;}
  
  
  /********* stage 3: random supervision *********/
  for (i = 0 ; i < N; i++) s[i] = X[i];
  for (sw = 0; sw <2*EQST; sw++) {
    sweep3();
  }
  
  /* sampling */
  for (j = 0; j < SAMS; j++) {
    for (sw = 0; sw < INTER; sw++)
      sweep3();
	  
    outfile<< BL;
    for (i = 0; i < N; i++) {
      if (i != N-1) outfile << s[i] << ", ";
      else outfile << s[i];
    }
    outfile << BR << ", ";
  }
  
  
  /********* stage 4: active supervision *********/
  for (i = 0 ; i < N; i++) s[i] = X[i];
  for (sw = 0; sw <2*EQST; sw++) {
    sweep4();
  }
  
  /* sampling */
  for (j = 0; j < SAMS; j++) {
    for (sw = 0; sw < INTER; sw++)
      sweep4();
	  
    outfile<< BL;
    for (i = 0; i < N; i++) {
      if (i != N-1) outfile << s[i] << ", ";
      else outfile << s[i];
    }
    outfile << BR << ", ";
  }  
  
  
  /* ++++++++++++++++ epilog ++++++++++++++++*/
  
  /* print original image */
  outfile<< BL;
  for (i = 0; i < N; i++) {
    if (i != N-1) outfile << X[i] << ", ";
    else outfile << X[i];
  }
  outfile << BR << ", ";
  
  /* print noisy y */
  outfile<< BL;
  for (i = 0; i < N; i++) {
    if (i != N-1) outfile << y[i] << ", ";
    else outfile << y[i];
  }
  outfile << BR << ", ";
  
  /* print register R */
  outfile<< BL;
  for (i = 0; i < N; i++) {
    if (i != N-1) outfile << R[i] << ", ";
    else outfile << R[i];
  }
  outfile << BR << ", ";
  
  /* print register R1 */
  outfile<< BL;
  for (i = 0; i < N; i++) {
    if (i != N-1) outfile << R1[i] << ", ";
    else outfile << R1[i];
  }
  outfile << BR << BR;
  
  outfile.close();
  
  return 0;
}
