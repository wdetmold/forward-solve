// Coupled integer-spin two-particle spectrum for any integer boost.
// Runtime channels carry (J,S,l); physical Ktilde-inverse couplings and all
// finite-volume geometry-induced partial-wave mixing are retained.

#include "cmframe.h"
#include "matrix.h"
#include "coupled_dd.h"
#include "utils.h"
#include "zeta.h"

#include <mpfr.h>

#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

using namespace std;

extern "C" {
void zgesvd_(char* jobu, char* jobvt, int* m, int* n, double* a,
             int* lda, double* singular_values, double* u, int* ldu,
             double* vt, int* ldvt, double* work, int* lwork,
             double* real_work, int* info);
void dd_real_from_string_c(double output[2],const char* input,int length);
}

namespace
{

const double pi=3.1415926535897932384626433832795028841971693993751;
typedef complex<double> Complex;
typedef vector<Complex> ComplexMatrix;

struct ScalarInput
{
   string text;
   double value;

   ScalarInput() : text("0"), value(0.0) {}
   explicit ScalarInput(const string& input)
       : text(input), value(stod(input)) {}
};

struct Channel
{
   int J;
   int S;
   int l;
   vector<ScalarInput> coefficients;
};

struct Coupling
{
   int first;
   int second;
   vector<ScalarInput> coefficients;
};

struct State
{
   int channel;
   int J;
   int S;
   int l;
   int mJ;
};

struct Config
{
   int dx=1;
   int dy=2;
   int dz=3;
   ScalarInput L=ScalarInput("7.8000000000000000");
   ScalarInput m1=ScalarInput("1.3000000000000000");
   ScalarInput m2=ScalarInput("2.7000000000000000");
   ScalarInput hbarc=ScalarInput("0.197326980459302506090223257659313");
   vector<Channel> channels;
   vector<Coupling> couplings;
   unsigned int requested_levels=11;
   unsigned int scan_points=250;
   unsigned int rescan_points=2048;
   unsigned int dd_threads=4;
   double u2_min=-30.0;
   double u2_max=numeric_limits<double>::quiet_NaN();
   double zeta_absolute_tolerance=1.0e-20;
   double zeta_relative_tolerance=1.0e-14;
   bool dd_enabled=true;
};

struct CubicOperation
{
   array<int,9> value;
};

struct IrrepDefinition
{
   string name;
   int dimension;
   vector<double> characters;
};

struct SymmetryBlock
{
   string name;
   int irrep_dimension;
   vector<vector<Complex> > basis;
};

struct TaggedRoot
{
   double u2;
   int block;
   int eigenvalue_index;
};

struct RootChecks
{
   double determinant_u2;
   double determinant_delta;
   double svd_u2;
   double svd_delta;
   double sigma_ratio;
   bool coarse_determinant_match;
   bool rescan_match;
};

struct DDRootResult
{
   LuscherologyDDRoot value;
   int status;
};

struct DDPipeResult
{
   unsigned int level;
   DDRootResult root;
};

double sqr(double value)
{
   return value*value;
}

LuscherologyDDReal dd_real_from_string(const string& text)
{
   LuscherologyDDReal result;
   dd_real_from_string_c(
         reinterpret_cast<double*>(&result),text.c_str(),int(text.size()));
   return result;
}

double parity_sign(int value)
{
   return (abs(value)%2==0) ? 1.0 : -1.0;
}

double factorial(int n)
{
   return (n<0) ? 0.0 : tgamma(double(n)+1.0);
}

double wigner_3j(int j1,int j2,int j3,int m1,int m2,int m3)
{
   if (m1+m2+m3!=0 || abs(m1)>j1 || abs(m2)>j2 || abs(m3)>j3 ||
       j3<abs(j1-j2) || j3>j1+j2) return 0.0;
   const double triangle=factorial(j1+j2-j3)*factorial(j1-j2+j3)*
         factorial(-j1+j2+j3)/factorial(j1+j2+j3+1);
   const double norm=sqrt(triangle*
         factorial(j1+m1)*factorial(j1-m1)*
         factorial(j2+m2)*factorial(j2-m2)*
         factorial(j3+m3)*factorial(j3-m3));
   const int zmin=max(0,max(j2-j3-m1,j1-j3+m2));
   const int zmax=min(j1+j2-j3,min(j1-m1,j2+m2));
   double sum=0.0;
   for (int z=zmin;z<=zmax;z++) {
      const double denominator=factorial(z)*factorial(j1+j2-j3-z)*
            factorial(j1-m1-z)*factorial(j2+m2-z)*
            factorial(j3-j2+m1+z)*factorial(j3-j1-m2+z);
      sum+=parity_sign(z)/denominator;
   }
   return parity_sign(j1-j2-m3)*norm*sum;
}

double clebsch_gordan(int j1,int m1,int j2,int m2,int J,int M)
{
   if (m1+m2!=M) return 0.0;
   return parity_sign(j1-j2+M)*sqrt(double(2*J+1))*
         wigner_3j(j1,j2,J,m1,m2,-M);
}

Complex integer_power(Complex value,int exponent)
{
   Complex result(1.0,0.0);
   for (int k=0;k<exponent;k++) result*=value;
   return result;
}

vector<string> split(const string& input,char delimiter)
{
   vector<string> fields;
   string field;
   istringstream stream(input);
   while (getline(stream,field,delimiter)) fields.push_back(field);
   return fields;
}

Channel parse_channel(const string& specification)
{
   const vector<string> halves=split(specification,':');
   if (halves.size()!=2) throw invalid_argument(
         "channel syntax is J,S,l:c0,c1,...");
   const vector<string> quantum_numbers=split(halves[0],',');
   if (quantum_numbers.size()!=3) throw invalid_argument(
         "channel syntax is J,S,l:c0,c1,...");
   Channel channel;
   channel.J=stoi(quantum_numbers[0]);
   channel.S=stoi(quantum_numbers[1]);
   channel.l=stoi(quantum_numbers[2]);
   const vector<string> coefficients=split(halves[1],',');
   if (coefficients.empty()) throw invalid_argument(
         "each channel needs at least one diagonal coefficient");
   for (unsigned int k=0;k<coefficients.size();k++)
      channel.coefficients.push_back(ScalarInput(coefficients[k]));
   return channel;
}

Coupling parse_coupling(const string& specification)
{
   const vector<string> halves=split(specification,':');
   if (halves.size()!=2) throw invalid_argument(
         "coupling syntax is channel1,channel2:c0,c1,...");
   const vector<string> indices=split(halves[0],',');
   if (indices.size()!=2) throw invalid_argument(
         "coupling syntax is channel1,channel2:c0,c1,...");
   Coupling coupling;
   coupling.first=stoi(indices[0]);
   coupling.second=stoi(indices[1]);
   const vector<string> coefficients=split(halves[1],',');
   if (coefficients.empty()) throw invalid_argument(
         "each coupling needs at least one coefficient");
   for (unsigned int k=0;k<coefficients.size();k++)
      coupling.coefficients.push_back(ScalarInput(coefficients[k]));
   return coupling;
}

void set_default_channels(Config& config)
{
   config.channels.clear();
   config.couplings.clear();
   config.channels.push_back(parse_channel(
         "1,1,0:-1.42857142857142857142857142857143,1.4,0.1"));
   config.channels.push_back(parse_channel("1,1,2:10.0,0.5"));
   config.couplings.push_back(parse_coupling("0,1:0.07"));
}

vector<State> make_states(const Config& config)
{
   vector<State> states;
   for (unsigned int channel=0;channel<config.channels.size();channel++)
      for (int mJ=-config.channels[channel].J;
           mJ<=config.channels[channel].J;mJ++)
         states.push_back(State{int(channel),config.channels[channel].J,
               config.channels[channel].S,config.channels[channel].l,mJ});
   return states;
}

int operation_determinant(const CubicOperation& operation)
{
   const array<int,9>& a=operation.value;
   return a[0]*(a[4]*a[8]-a[5]*a[7])
         -a[1]*(a[3]*a[8]-a[5]*a[6])
         +a[2]*(a[3]*a[7]-a[4]*a[6]);
}

int operation_trace(const CubicOperation& operation)
{
   return operation.value[0]+operation.value[4]+operation.value[8];
}

array<int,3> apply_operation(const CubicOperation& operation,
                             const array<int,3>& vector)
{
   array<int,3> result={{0,0,0}};
   for (int row=0;row<3;row++)
      for (int col=0;col<3;col++)
         result[row]+=operation.value[3*row+col]*vector[col];
   return result;
}

bool operation_less(const CubicOperation& first,
                    const CubicOperation& second)
{
   return first.value<second.value;
}

vector<CubicOperation> little_group(int dx,int dy,int dz)
{
   const array<int,3> momentum={{dx,dy,dz}};
   const int permutations[6][3]={
      {0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
   vector<CubicOperation> group;
   for (int permutation=0;permutation<6;permutation++) {
      for (int signs=0;signs<8;signs++) {
         CubicOperation operation;
         operation.value.fill(0);
         for (int row=0;row<3;row++) {
            const int sign=(signs&(1<<row)) ? -1 : 1;
            operation.value[3*row+permutations[permutation][row]]=sign;
         }
         if (apply_operation(operation,momentum)==momentum)
            group.push_back(operation);
      }
   }
   sort(group.begin(),group.end(),operation_less);
   return group;
}

bool is_identity(const CubicOperation& operation)
{
   static const array<int,9> identity={{1,0,0,0,1,0,0,0,1}};
   return operation.value==identity;
}

string little_group_name(unsigned int order)
{
   if (order==1) return "C1";
   if (order==2) return "Cs";
   if (order==4) return "C2v";
   if (order==6) return "C3v";
   if (order==8) return "C4v";
   if (order==48) return "Oh";
   ostringstream message;
   message << "unsupported cubic little-group order " << order;
   throw runtime_error(message.str());
}

vector<IrrepDefinition> irrep_definitions(
      const vector<CubicOperation>& group)
{
   const string name=little_group_name(group.size());
   vector<IrrepDefinition> result;
   if (name=="C1") {
      result.push_back(IrrepDefinition{"A",1,vector<double>(1,1.0)});
      return result;
   }

   vector<int> classes(group.size(),0);
   if (name=="Oh") {
      const double table[5][5]={
         {1,1,1,1,1},{1,1,1,-1,-1},{2,-1,2,0,0},
         {3,0,-1,1,-1},{3,0,-1,-1,1}};
      const char* base_names[5]={"A1","A2","E","T1","T2"};
      const int dimensions[5]={1,1,2,3,3};
      for (int parity=0;parity<2;parity++)
         for (int irrep=0;irrep<5;irrep++) {
            vector<double> characters(group.size());
            for (unsigned int g=0;g<group.size();g++) {
               CubicOperation proper=group[g];
               const int determinant=operation_determinant(proper);
               if (determinant<0)
                  for (int k=0;k<9;k++) proper.value[k]=-proper.value[k];
               int cubic_class=-1;
               const int trace=operation_trace(proper);
               if (is_identity(proper)) cubic_class=0;
               else if (trace==0) cubic_class=1;
               else if (trace==1) cubic_class=3;
               else if (trace==-1) {
                  int diagonal_nonzero=0;
                  for (int k=0;k<3;k++)
                     if (proper.value[3*k+k]!=0) diagonal_nonzero++;
                  cubic_class=(diagonal_nonzero==3) ? 2 : 4;
               }
               if (cubic_class<0) throw runtime_error(
                     "could not classify an Oh operation");
               const double inversion_character=
                     (parity==0 || determinant>0) ? 1.0 : -1.0;
               characters[g]=inversion_character*
                     table[irrep][cubic_class];
            }
            result.push_back(IrrepDefinition{
                  string(base_names[irrep])+(parity==0 ? "g" : "u"),
                  dimensions[irrep],characters});
         }
      return result;
   }

   if (name=="Cs") {
      for (unsigned int g=0;g<group.size();g++)
         classes[g]=is_identity(group[g]) ? 0 : 1;
      const double table[2][2]={{1,1},{1,-1}};
      const char* names[2]={"A_prime","A_double_prime"};
      for (int irrep=0;irrep<2;irrep++) {
         vector<double> characters(group.size());
         for (unsigned int g=0;g<group.size();g++)
            characters[g]=table[irrep][classes[g]];
         result.push_back(IrrepDefinition{names[irrep],1,characters});
      }
      return result;
   }

   if (name=="C2v") {
      vector<unsigned int> reflections;
      for (unsigned int g=0;g<group.size();g++) {
         if (is_identity(group[g])) classes[g]=0;
         else if (operation_determinant(group[g])>0) classes[g]=1;
         else reflections.push_back(g);
      }
      if (reflections.size()!=2) throw runtime_error(
            "could not classify C2v reflections");
      classes[reflections[0]]=2;
      classes[reflections[1]]=3;
      const double table[4][4]={
         {1,1,1,1},{1,1,-1,-1},{1,-1,1,-1},{1,-1,-1,1}};
      const char* names[4]={"A1","A2","B1","B2"};
      for (int irrep=0;irrep<4;irrep++) {
         vector<double> characters(group.size());
         for (unsigned int g=0;g<group.size();g++)
            characters[g]=table[irrep][classes[g]];
         result.push_back(IrrepDefinition{names[irrep],1,characters});
      }
      return result;
   }

   if (name=="C3v") {
      for (unsigned int g=0;g<group.size();g++) {
         if (is_identity(group[g])) classes[g]=0;
         else if (operation_determinant(group[g])>0) classes[g]=1;
         else classes[g]=2;
      }
      const double table[3][3]={{1,1,1},{1,1,-1},{2,-1,0}};
      const char* names[3]={"A1","A2","E"};
      const int dimensions[3]={1,1,2};
      for (int irrep=0;irrep<3;irrep++) {
         vector<double> characters(group.size());
         for (unsigned int g=0;g<group.size();g++)
            characters[g]=table[irrep][classes[g]];
         result.push_back(IrrepDefinition{
               names[irrep],dimensions[irrep],characters});
      }
      return result;
   }

   if (name=="C4v") {
      for (unsigned int g=0;g<group.size();g++) {
         if (is_identity(group[g])) {
            classes[g]=0;
         }
         else if (operation_determinant(group[g])>0) {
            classes[g]=(operation_trace(group[g])<0) ? 2 : 1;
         }
         else {
            int diagonal_nonzero=0;
            for (int k=0;k<3;k++)
               if (group[g].value[3*k+k]!=0) diagonal_nonzero++;
            classes[g]=(diagonal_nonzero==3) ? 3 : 4;
         }
      }
      const double table[5][5]={
         {1,1,1,1,1},{1,1,1,-1,-1},{1,-1,1,1,-1},
         {1,-1,1,-1,1},{2,0,-2,0,0}};
      const char* names[5]={"A1","A2","B1","B2","E"};
      const int dimensions[5]={1,1,1,1,2};
      for (int irrep=0;irrep<5;irrep++) {
         vector<double> characters(group.size());
         for (unsigned int g=0;g<group.size();g++)
            characters[g]=table[irrep][classes[g]];
         result.push_back(IrrepDefinition{
               names[irrep],dimensions[irrep],characters});
      }
      return result;
   }
   throw runtime_error("unhandled little group");
}

Complex solid_harmonic(int l,int m,double x,double y,double z)
{
   if (m>=0) {
      YLMpoly harmonic(l,m);
      return harmonic.value(x,y,z);
   }
   YLMpoly harmonic(l,-m);
   return parity_sign(m)*conj(harmonic.value(x,y,z));
}

ComplexMatrix identity_matrix(int dimension)
{
   ComplexMatrix result(dimension*dimension,Complex(0.0,0.0));
   for (int k=0;k<dimension;k++) result[dimension*k+k]=1.0;
   return result;
}

ComplexMatrix multiply_matrix(const ComplexMatrix& first,
                              const ComplexMatrix& second,int dimension)
{
   ComplexMatrix result(dimension*dimension,Complex(0.0,0.0));
   for (int row=0;row<dimension;row++)
      for (int col=0;col<dimension;col++)
         for (int k=0;k<dimension;k++)
            result[dimension*row+col]+=
                  first[dimension*row+k]*second[dimension*k+col];
   return result;
}

ComplexMatrix inverse_matrix(ComplexMatrix matrix,int dimension)
{
   ComplexMatrix inverse=identity_matrix(dimension);
   for (int col=0;col<dimension;col++) {
      int pivot=col;
      for (int row=col+1;row<dimension;row++)
         if (abs(matrix[dimension*row+col])>
             abs(matrix[dimension*pivot+col])) pivot=row;
      if (abs(matrix[dimension*pivot+col])<1.0e-13)
         throw runtime_error("spherical-harmonic interpolation is singular");
      if (pivot!=col) {
         for (int k=0;k<dimension;k++) {
            swap(matrix[dimension*col+k],matrix[dimension*pivot+k]);
            swap(inverse[dimension*col+k],inverse[dimension*pivot+k]);
         }
      }
      const Complex diagonal=matrix[dimension*col+col];
      for (int k=0;k<dimension;k++) {
         matrix[dimension*col+k]/=diagonal;
         inverse[dimension*col+k]/=diagonal;
      }
      for (int row=0;row<dimension;row++) {
         if (row==col) continue;
         const Complex factor=matrix[dimension*row+col];
         for (int k=0;k<dimension;k++) {
            matrix[dimension*row+k]-=factor*matrix[dimension*col+k];
            inverse[dimension*row+k]-=factor*inverse[dimension*col+k];
         }
      }
   }
   return inverse;
}

ComplexMatrix angular_representation(int l,
                                     const CubicOperation& operation)
{
   const int dimension=2*l+1;
   ComplexMatrix samples(dimension*dimension);
   ComplexMatrix transformed(dimension*dimension);
   const double golden=0.6180339887498948482;
   for (int point=0;point<dimension;point++) {
      const double z=-0.86+1.72*(double(point)+0.37)/double(dimension);
      const double phi=2.0*pi*fmod((double(point)+0.23)*golden,1.0);
      const double radius=sqrt(max(0.0,1.0-z*z));
      const array<double,3> x={{radius*cos(phi),radius*sin(phi),z}};
      array<double,3> inverse_x={{0.0,0.0,0.0}};
      for (int row=0;row<3;row++)
         for (int col=0;col<3;col++)
            inverse_x[row]+=operation.value[3*col+row]*x[col];
      for (int m=-l;m<=l;m++) {
         samples[dimension*point+(m+l)]=
               solid_harmonic(l,m,x[0],x[1],x[2]);
         transformed[dimension*point+(m+l)]=
               solid_harmonic(l,m,inverse_x[0],inverse_x[1],inverse_x[2]);
      }
   }
   return multiply_matrix(
         inverse_matrix(samples,dimension),transformed,dimension);
}

ComplexMatrix full_representation(const vector<State>& states,
                                  const CubicOperation& operation)
{
   const int dimension=int(states.size());
   ComplexMatrix result(dimension*dimension,Complex(0.0,0.0));
   CubicOperation proper=operation;
   const bool improper=operation_determinant(operation)<0;
   if (improper)
      for (int k=0;k<9;k++) proper.value[k]=-proper.value[k];
   int offset=0;
   while (offset<dimension) {
      const int J=states[offset].J;
      const int l=states[offset].l;
      const int block_dimension=2*J+1;
      const double inversion_phase=improper ? parity_sign(l) : 1.0;
      const ComplexMatrix block=angular_representation(J,proper);
      for (int row=0;row<block_dimension;row++)
         for (int col=0;col<block_dimension;col++)
            result[dimension*(offset+row)+offset+col]=
                  inversion_phase*conj(
                        block[block_dimension*row+col]);
      offset+=block_dimension;
   }
   return result;
}

vector<vector<Complex> > orthonormal_range(
      const ComplexMatrix& projector,int dimension)
{
   vector<vector<Complex> > basis;
   for (int col=0;col<dimension;col++) {
      vector<Complex> candidate(dimension);
      for (int row=0;row<dimension;row++)
         candidate[row]=projector[dimension*row+col];
      for (unsigned int prior=0;prior<basis.size();prior++) {
         Complex overlap(0.0,0.0);
         for (int row=0;row<dimension;row++)
            overlap+=conj(basis[prior][row])*candidate[row];
         for (int row=0;row<dimension;row++)
            candidate[row]-=overlap*basis[prior][row];
      }
      double norm2=0.0;
      for (int row=0;row<dimension;row++) norm2+=norm(candidate[row]);
      if (norm2>1.0e-18) {
         const double inverse_norm=1.0/sqrt(norm2);
         for (int row=0;row<dimension;row++)
            candidate[row]*=inverse_norm;
         basis.push_back(candidate);
      }
   }
   return basis;
}

vector<SymmetryBlock> make_symmetry_blocks(
      const Config& config,const vector<State>& states,
      string& group_name,double& maximum_commutator_placeholder)
{
   const vector<CubicOperation> group=
         little_group(config.dx,config.dy,config.dz);
   group_name=little_group_name(group.size());
   const vector<IrrepDefinition> irreps=irrep_definitions(group);
   const int dimension=int(states.size());
   vector<ComplexMatrix> representations;
   for (unsigned int g=0;g<group.size();g++)
      representations.push_back(full_representation(states,group[g]));

   int reflection=-1;
   int quarter_turn=-1;
   for (unsigned int g=0;g<group.size();g++)
      if (operation_determinant(group[g])<0) {
         reflection=int(g);
         break;
      }
   if (group_name=="Oh")
      for (unsigned int g=0;g<group.size();g++)
         if (operation_determinant(group[g])>0 &&
             operation_trace(group[g])==1) {
            quarter_turn=int(g);
            break;
         }

   vector<SymmetryBlock> blocks;
   int represented_dimension=0;
   for (unsigned int irrep=0;irrep<irreps.size();irrep++) {
      ComplexMatrix projector(dimension*dimension,Complex(0.0,0.0));
      for (unsigned int g=0;g<group.size();g++)
         for (int k=0;k<dimension*dimension;k++)
            projector[k]+=double(irreps[irrep].dimension)*
                  irreps[irrep].characters[g]*representations[g][k]/
                  double(group.size());
      if (group_name=="Oh" && irreps[irrep].dimension>1) {
         if (quarter_turn<0) throw runtime_error(
               "Oh row selector has no quarter turn");
         const ComplexMatrix rotation=representations[quarter_turn];
         const ComplexMatrix rotation2=multiply_matrix(
               rotation,rotation,dimension);
         const ComplexMatrix rotation3=multiply_matrix(
               rotation2,rotation,dimension);
         const double eigenvalue=
               (irreps[irrep].name.find("T2")==0) ? -1.0 : 1.0;
         ComplexMatrix selector=identity_matrix(dimension);
         for (int k=0;k<dimension*dimension;k++)
            selector[k]=0.25*(selector[k]+
                  eigenvalue*rotation[k]+rotation2[k]+
                  eigenvalue*rotation3[k]);
         projector=multiply_matrix(projector,selector,dimension);
      }
      else if (irreps[irrep].dimension==2) {
         if (reflection<0) throw runtime_error(
               "two-dimensional irrep has no reflection row selector");
         ComplexMatrix selector=identity_matrix(dimension);
         for (int k=0;k<dimension*dimension;k++)
            selector[k]=0.5*(selector[k]+representations[reflection][k]);
         projector=multiply_matrix(projector,selector,dimension);
      }
      vector<vector<Complex> > basis=
            orthonormal_range(projector,dimension);
      if (!basis.empty()) {
         represented_dimension+=int(basis.size())*irreps[irrep].dimension;
         blocks.push_back(SymmetryBlock{
               irreps[irrep].name,irreps[irrep].dimension,basis});
      }
   }
   if (represented_dimension!=dimension)
      throw runtime_error("little-group projectors do not span the basis");
   maximum_commutator_placeholder=0.0;
   return blocks;
}

void kinematics(double u2,const Config& config,double& gamma,
                vector<double>& shift)
{
   const double mref=config.m1.value/config.hbarc.value;
   const double mref_L=mref*config.L.value;
   EcmTransform transform(
         config.dx,config.dy,config.dz,mref_L,1.0,
         config.m2.value/config.m1.value);
   const double q2_over_mref2=sqr(2.0*pi/mref_L)*u2;
   double returned_u2=0.0;
   transform.getGammaSvecUsqFromQcmsq(
         q2_over_mref2,gamma,shift,returned_u2);
}

double polynomial(const vector<ScalarInput>& coefficients,double p2)
{
   double result=coefficients.back().value;
   for (int coefficient=int(coefficients.size())-2;
        coefficient>=0;coefficient--)
      result=result*p2+coefficients[coefficient].value;
   return result;
}

Complex orbital_box_element(
      int lp,int mp,int l,int m,const map<pair<int,int>,Complex>& zeta,
      const Complex& u,double gamma)
{
   Complex value(0.0,0.0);
   for (int j=abs(lp-l);j<=lp+l;j++) {
      if ((lp+j+l)%2!=0) continue;
      const int sm=mp-m;
      if (abs(sm)>j) continue;
      const double coefficient=parity_sign(mp)*
            sqrt(double((2*lp+1)*(2*j+1)*(2*l+1)))*
            wigner_3j(lp,j,l,0,0,0)*
            wigner_3j(lp,j,l,-mp,sm,m);
      value+=coefficient*zeta.at(make_pair(j,sm))*
            integer_power(u,lp+l-j)/(gamma*pow(pi,1.5));
   }
   return value;
}

ComplexMatrix quantization_matrix(double u2,const Config& config,
                                  const vector<State>& states)
{
   double gamma=0.0;
   vector<double> shift;
   kinematics(u2,config,gamma,shift);
   const int dimension=int(states.size());
   int lmax=0;
   for (unsigned int channel=0;channel<config.channels.size();channel++)
      lmax=max(lmax,config.channels[channel].l);
   map<pair<int,int>,Complex> zeta;
   const Complex u=sqrt(Complex(u2,0.0));
   for (int j=0;j<=2*lmax;j++) {
      for (int m=0;m<=j;m++) {
         const Complex value=zetaRGL(j,m,shift,gamma,u2);
         zeta[make_pair(j,m)]=value;
         if (m>0)
            zeta[make_pair(j,-m)]=parity_sign(m)*conj(value);
      }
   }

   ComplexMatrix result(dimension*dimension,Complex(0.0,0.0));
   for (int row=0;row<dimension;row++) {
      const int lp=states[row].l;
      const int Sp=states[row].S;
      const int Jp=states[row].J;
      const int mJp=states[row].mJ;
      for (int col=0;col<dimension;col++) {
         const int l=states[col].l;
         const int S=states[col].S;
         const int J=states[col].J;
         const int mJ=states[col].mJ;
         Complex value(0.0,0.0);
         if (Sp==S)
            for (int mS=-S;mS<=S;mS++) {
               const int mlp=mJp-mS;
               const int ml=mJ-mS;
               if (abs(mlp)>lp || abs(ml)>l) continue;
               const double cgp=clebsch_gordan(
                     lp,mlp,S,mS,Jp,mJp);
               const double cg=clebsch_gordan(
                     l,ml,S,mS,J,mJ);
               if (cgp==0.0 || cg==0.0) continue;
               value+=cgp*cg*orbital_box_element(
                     lp,mlp,l,ml,zeta,u,gamma);
            }
         result[dimension*row+col]=-value;
      }
   }

   const double momentum_unit=2.0*pi/config.L.value;
   const double p2=sqr(momentum_unit)*u2;
   for (int row=0;row<dimension;row++) {
      const Channel& channel=config.channels[states[row].channel];
      result[dimension*row+row]+=polynomial(
            channel.coefficients,p2)/
            pow(momentum_unit,2*channel.l+1);
   }
   for (unsigned int coupling_index=0;
        coupling_index<config.couplings.size();coupling_index++) {
      const Coupling& coupling=config.couplings[coupling_index];
      const double value=polynomial(coupling.coefficients,p2);
      for (int row=0;row<dimension;row++)
         if (states[row].channel==coupling.first)
            for (int col=0;col<dimension;col++)
               if (states[col].channel==coupling.second &&
                   states[row].mJ==states[col].mJ) {
                  result[dimension*row+col]+=value;
                  result[dimension*col+row]+=value;
               }
   }
   return result;
}

pair<double,double> matrix_invariance_defects(
      double u2,const Config& config,const vector<State>& states)
{
   const ComplexMatrix matrix=quantization_matrix(u2,config,states);
   const int dimension=int(states.size());
   double scale=0.0;
   double hermiticity=0.0;
   for (int row=0;row<dimension;row++)
      for (int col=0;col<dimension;col++) {
         scale=max(scale,abs(matrix[dimension*row+col]));
         hermiticity=max(hermiticity,abs(
               matrix[dimension*row+col]-
               conj(matrix[dimension*col+row])));
      }

   double commutator=0.0;
   const vector<CubicOperation> group=
         little_group(config.dx,config.dy,config.dz);
   for (unsigned int operation=0;operation<group.size();operation++) {
      const ComplexMatrix representation=
            full_representation(states,group[operation]);
      const ComplexMatrix left=multiply_matrix(
            matrix,representation,dimension);
      const ComplexMatrix right=multiply_matrix(
            representation,matrix,dimension);
      for (int k=0;k<dimension*dimension;k++)
         commutator=max(commutator,abs(left[k]-right[k]));
   }
   return make_pair(
         hermiticity/(1.0+scale),commutator/(1.0+scale));
}

double even_odd_mixing_ratio(double u2,const Config& config,
                             const vector<State>& states)
{
   const ComplexMatrix matrix=quantization_matrix(u2,config,states);
   const int dimension=int(states.size());
   double scale=0.0;
   double mixing=0.0;
   for (int row=0;row<dimension;row++)
      for (int col=0;col<dimension;col++) {
         scale=max(scale,abs(matrix[dimension*row+col]));
         if ((states[row].l-states[col].l)%2!=0)
            mixing=max(mixing,abs(matrix[dimension*row+col]));
      }
   return mixing/(1.0+scale);
}

ComplexMatrix reduced_matrix(double u2,const Config& config,
                             const vector<State>& states,
                             const SymmetryBlock& block)
{
   const ComplexMatrix full=quantization_matrix(u2,config,states);
   const int full_dimension=int(states.size());
   const int dimension=int(block.basis.size());
   ComplexMatrix reduced(dimension*dimension,Complex(0.0,0.0));
   for (int row=0;row<dimension;row++)
      for (int col=0;col<dimension;col++)
         for (int i=0;i<full_dimension;i++)
            for (int j=0;j<full_dimension;j++)
               reduced[dimension*row+col]+=
                     conj(block.basis[row][i])*full[full_dimension*i+j]*
                     block.basis[col][j];
   for (int row=0;row<dimension;row++) {
      reduced[dimension*row+row]=
            Complex(real(reduced[dimension*row+row]),0.0);
      for (int col=row+1;col<dimension;col++) {
         const Complex value=0.5*(
               reduced[dimension*row+col]+
               conj(reduced[dimension*col+row]));
         reduced[dimension*row+col]=value;
         reduced[dimension*col+row]=conj(value);
      }
   }
   return reduced;
}

Complex scaled_determinant(ComplexMatrix matrix,int dimension)
{
   Complex determinant(1.0,0.0);
   for (int row=0;row<dimension;row++) {
      double scale=0.0;
      for (int col=0;col<dimension;col++)
         scale=max(scale,abs(matrix[dimension*row+col]));
      if (scale==0.0) return Complex(0.0,0.0);
      for (int col=0;col<dimension;col++)
         matrix[dimension*row+col]/=scale;
   }
   for (int col=0;col<dimension;col++) {
      int pivot=col;
      for (int row=col+1;row<dimension;row++)
         if (abs(matrix[dimension*row+col])>
             abs(matrix[dimension*pivot+col])) pivot=row;
      if (abs(matrix[dimension*pivot+col])==0.0)
         return Complex(0.0,0.0);
      if (pivot!=col) {
         for (int k=0;k<dimension;k++)
            swap(matrix[dimension*col+k],matrix[dimension*pivot+k]);
         determinant=-determinant;
      }
      const Complex diagonal=matrix[dimension*col+col];
      determinant*=diagonal;
      for (int row=col+1;row<dimension;row++) {
         const Complex factor=matrix[dimension*row+col]/diagonal;
         for (int k=col+1;k<dimension;k++)
            matrix[dimension*row+k]-=
                  factor*matrix[dimension*col+k];
      }
   }
   return determinant;
}

double determinant_residual(double u2,const Config& config,
                            const vector<State>& states,
                            const SymmetryBlock& block)
{
   const ComplexMatrix matrix=reduced_matrix(u2,config,states,block);
   const Complex determinant=
         scaled_determinant(matrix,int(block.basis.size()));
   if (!isfinite(real(determinant)) || !isfinite(imag(determinant)))
      return numeric_limits<double>::quiet_NaN();
   if (abs(imag(determinant))>1.0e-8*(1.0+abs(real(determinant))))
      throw runtime_error("quantization determinant is not real");
   return real(determinant);
}

vector<double> block_eigenvalues(double u2,const Config& config,
                                 const vector<State>& states,
                                 const SymmetryBlock& block)
{
   const ComplexMatrix reduced=reduced_matrix(u2,config,states,block);
   const int dimension=int(block.basis.size());
   ComplexHermitianMatrix matrix(dimension);
   for (int row=0;row<dimension;row++)
      for (int col=row;col<dimension;col++)
         matrix.put(row,col,reduced[dimension*row+col]);
   Diagonalizer diagonalizer;
   vector<double> eigenvalues;
   diagonalizer.getEigenvalues(matrix,eigenvalues);
   return eigenvalues;
}

vector<double> singular_values(double u2,const Config& config,
                               const vector<State>& states,
                               const SymmetryBlock& block)
{
   const ComplexMatrix reduced=reduced_matrix(u2,config,states,block);
   int dimension=int(block.basis.size());
   vector<double> matrix(2*dimension*dimension,0.0);
   for (int row=0;row<dimension;row++)
      for (int col=0;col<dimension;col++) {
         const Complex value=reduced[dimension*row+col];
         const int index=2*(row+dimension*col);
         matrix[index]=real(value);
         matrix[index+1]=imag(value);
      }
   vector<double> values(dimension,0.0);
   int lda=dimension,ldu=1,ldvt=1,info=0;
   int lwork=max(1,8*dimension);
   vector<double> work(2*lwork,0.0);
   vector<double> real_work(max(1,5*dimension),0.0);
   double unused_u=0.0,unused_vt=0.0;
   char job='N';
   zgesvd_(&job,&job,&dimension,&dimension,&matrix[0],&lda,&values[0],
           &unused_u,&ldu,&unused_vt,&ldvt,&work[0],&lwork,
           &real_work[0],&info);
   if (info!=0) throw runtime_error("LAPACK zgesvd failed");
   return values;
}

double normalized_sigma(double u2,const Config& config,
                        const vector<State>& states,
                        const SymmetryBlock& block)
{
   const vector<double> values=singular_values(u2,config,states,block);
   if (values.empty()) return numeric_limits<double>::infinity();
   return values.back()/(1.0+values.front());
}

double ecm_from_u2(double u2,const Config& config)
{
   const double p2=sqr(2.0*pi/config.L.value)*u2;
   const double m1=config.m1.value/config.hbarc.value;
   const double m2=config.m2.value/config.hbarc.value;
   return sqrt(m1*m1+p2)+sqrt(m2*m2+p2);
}

double elab_from_ecm(double ecm,const Config& config)
{
   const double d2=double(config.dx*config.dx+
                          config.dy*config.dy+config.dz*config.dz);
   return sqrt(ecm*ecm+sqr(2.0*pi/config.L.value)*d2);
}

vector<double> free_poles(const Config& config)
{
   const double upper=isfinite(config.u2_max) ? config.u2_max
         : max(20.0,2.0*double(config.requested_levels));
   const int largest=max(abs(config.dx),max(abs(config.dy),abs(config.dz)));
   const int nmax=max(7,int(ceil(sqrt(max(0.0,upper))))+largest+3);
   const double m1=config.m1.value/config.hbarc.value;
   const double m2=config.m2.value/config.hbarc.value;
   const double unit=2.0*pi/config.L.value;
   const double total_p2=sqr(unit)*double(
         config.dx*config.dx+config.dy*config.dy+config.dz*config.dz);
   vector<double> poles;
   for (int nx=-nmax;nx<=nmax;nx++)
      for (int ny=-nmax;ny<=nmax;ny++)
         for (int nz=-nmax;nz<=nmax;nz++) {
            const double p1sq=sqr(unit)*double(nx*nx+ny*ny+nz*nz);
            const int mx=config.dx-nx;
            const int my=config.dy-ny;
            const int mz=config.dz-nz;
            const double p2sq=sqr(unit)*double(mx*mx+my*my+mz*mz);
            const double elab=sqrt(m1*m1+p1sq)+sqrt(m2*m2+p2sq);
            const double ecmsq=elab*elab-total_p2;
            const double q2=0.25*ecmsq-0.5*(m1*m1+m2*m2)+
                  0.25*sqr(m1*m1-m2*m2)/ecmsq;
            const double u2=q2/sqr(unit);
            if (u2>config.u2_min && u2<upper) poles.push_back(u2);
         }
   sort(poles.begin(),poles.end());
   vector<double> unique;
   for (unsigned int k=0;k<poles.size();k++)
      if (unique.empty() || abs(poles[k]-unique.back())>1.0e-8)
         unique.push_back(poles[k]);
   return unique;
}

vector<double> search_bounds(const Config& config)
{
   vector<double> bounds;
   bounds.push_back(config.u2_min);
   const vector<double> poles=free_poles(config);
   bounds.insert(bounds.end(),poles.begin(),poles.end());
   bounds.push_back(isfinite(config.u2_max) ? config.u2_max
         : max(20.0,2.0*double(config.requested_levels)));
   return bounds;
}

double bisect_determinant(double lo,double hi,const Config& config,
                          const vector<State>& states,
                          const SymmetryBlock& block)
{
   double flo=determinant_residual(lo,config,states,block);
   for (int iteration=0;iteration<100;iteration++) {
      const double mid=0.5*(lo+hi);
      const double fmid=determinant_residual(mid,config,states,block);
      if (flo*fmid<=0.0) {
         hi=mid;
      }
      else {
         lo=mid;
         flo=fmid;
      }
      if (abs(hi-lo)<4.0*numeric_limits<double>::epsilon()*
            max(1.0,abs(mid))) break;
   }
   return 0.5*(lo+hi);
}

double brent_eigenvalue(double lo,double hi,int eigenvalue_index,
                        const Config& config,const vector<State>& states,
                        const SymmetryBlock& block)
{
   const auto value=[&](double u2) {
      return block_eigenvalues(u2,config,states,block).at(
            eigenvalue_index);
   };
   double a=lo,b=hi,c=hi,d=0.0,e=0.0;
   double fa=value(a),fb=value(b),fc=fb;
   if (fa*fb>0.0) throw runtime_error("eigenvalue root is not bracketed");
   for (int iteration=0;iteration<100;iteration++) {
      if (fb*fc>0.0) {
         c=a;
         fc=fa;
         d=e=b-a;
      }
      if (abs(fc)<abs(fb)) {
         const double old_b=b,old_fb=fb;
         a=old_b; fa=old_fb;
         b=c; fb=fc;
         c=old_b; fc=old_fb;
      }
      const double tolerance=4.0*numeric_limits<double>::epsilon()*
            max(1.0,abs(b));
      const double midpoint=0.5*(c-b);
      if (abs(midpoint)<=tolerance || fb==0.0) return b;
      if (abs(e)>=tolerance && abs(fa)>abs(fb)) {
         double s=fb/fa,p=0.0,q=0.0;
         if (a==c) {
            p=2.0*midpoint*s;
            q=1.0-s;
         }
         else {
            q=fa/fc;
            const double r=fb/fc;
            p=s*(2.0*midpoint*q*(q-r)-(b-a)*(r-1.0));
            q=(q-1.0)*(r-1.0)*(s-1.0);
         }
         if (p>0.0) q=-q;
         p=abs(p);
         if (2.0*p<min(3.0*midpoint*q-abs(tolerance*q),
                        abs(e*q))) {
            e=d;
            d=p/q;
         }
         else {
            d=midpoint;
            e=d;
         }
      }
      else {
         d=midpoint;
         e=d;
      }
      a=b;
      fa=fb;
      b+=(abs(d)>tolerance) ? d : copysign(tolerance,midpoint);
      fb=value(b);
   }
   return b;
}

vector<double> coarse_determinant_roots(
      const Config& config,const vector<State>& states,
      const SymmetryBlock& block,const vector<double>& bounds)
{
   vector<double> roots;
   for (unsigned int interval=0;interval+1<bounds.size();interval++) {
      const double margin=1.0e-10*(
            1.0+max(abs(bounds[interval]),abs(bounds[interval+1])));
      const double lo=bounds[interval]+margin;
      const double hi=bounds[interval+1]-margin;
      if (lo>=hi) continue;
      double previous_x=lo;
      double previous_f=determinant_residual(
            previous_x,config,states,block);
      for (unsigned int sample=1;sample<=config.scan_points;sample++) {
         const double x=lo+(hi-lo)*double(sample)/
               double(config.scan_points);
         const double f=determinant_residual(x,config,states,block);
         if (isfinite(previous_f) && isfinite(f) &&
             previous_f*f<=0.0 && previous_f!=f)
            roots.push_back(bisect_determinant(
                  previous_x,x,config,states,block));
         previous_x=x;
         previous_f=f;
      }
   }
   sort(roots.begin(),roots.end());
   roots.erase(unique(roots.begin(),roots.end(),[](double a,double b) {
      return abs(a-b)<1.0e-10*(1.0+abs(a));
   }),roots.end());
   return roots;
}

void append_eigenflow_interval_roots(
      const Config& config,const vector<State>& states,
      const vector<SymmetryBlock>& blocks,const vector<double>& bounds,
      unsigned int interval,unsigned int scan_points,
      vector<TaggedRoot>& roots)
{
   for (unsigned int block_index=0;
        block_index<blocks.size();block_index++) {
      const SymmetryBlock& block=blocks[block_index];
      const int dimension=int(block.basis.size());
      const double margin=1.0e-10*(
            1.0+max(abs(bounds[interval]),abs(bounds[interval+1])));
      const double lo=bounds[interval]+margin;
      const double hi=bounds[interval+1]-margin;
      if (lo>=hi) continue;
      double previous_x=lo;
      vector<double> previous=block_eigenvalues(
            previous_x,config,states,block);
      for (unsigned int sample=1;sample<=scan_points;sample++) {
         const double x=lo+(hi-lo)*double(sample)/double(scan_points);
         const vector<double> current=block_eigenvalues(
               x,config,states,block);
         for (int eigenvalue=0;eigenvalue<dimension;eigenvalue++) {
            if (previous[eigenvalue]*current[eigenvalue]<=0.0 &&
                previous[eigenvalue]!=current[eigenvalue]) {
               const double root=brent_eigenvalue(
                     previous_x,x,eigenvalue,config,states,block);
               bool duplicate=false;
               for (unsigned int k=0;k<roots.size();k++)
                  if (roots[k].block==int(block_index) &&
                      abs(roots[k].u2-root)<
                        1.0e-10*(1.0+abs(root))) duplicate=true;
               if (!duplicate) roots.push_back(TaggedRoot{
                     root,int(block_index),eigenvalue});
            }
         }
         previous_x=x;
         previous=current;
      }
   }
}

vector<TaggedRoot> eigenflow_roots(
      const Config& config,const vector<State>& states,
      const vector<SymmetryBlock>& blocks,const vector<double>& bounds,
      unsigned int& covered_intervals)
{
   vector<TaggedRoot> roots;
   covered_intervals=0;
   for (unsigned int interval=0;interval+1<bounds.size();interval++) {
      append_eigenflow_interval_roots(
            config,states,blocks,bounds,interval,
            config.scan_points,roots);
      if (config.rescan_points!=config.scan_points)
         append_eigenflow_interval_roots(
               config,states,blocks,bounds,interval,
               config.rescan_points,roots);
      covered_intervals=interval+1;
      // Apply the level limit only after every block and every discovery grid
      // has completed the current pole interval.
      if (roots.size()>=config.requested_levels) break;
   }
   sort(roots.begin(),roots.end(),[](const TaggedRoot& first,
                                    const TaggedRoot& second) {
      return first.u2<second.u2;
   });
   return roots;
}

pair<double,double> root_window(
      const TaggedRoot& root,const vector<TaggedRoot>& roots,
      const vector<double>& bounds)
{
   double lo=-numeric_limits<double>::infinity();
   double hi=numeric_limits<double>::infinity();
   for (unsigned int k=0;k<roots.size();k++) {
      if (roots[k].block!=root.block || roots[k].u2==root.u2) continue;
      if (roots[k].u2<root.u2) lo=max(lo,0.5*(roots[k].u2+root.u2));
      else hi=min(hi,0.5*(roots[k].u2+root.u2));
   }
   for (unsigned int k=0;k<bounds.size();k++) {
      if (bounds[k]<root.u2) lo=max(lo,bounds[k]);
      else if (bounds[k]>root.u2) {
         hi=min(hi,bounds[k]);
         break;
      }
   }
   return make_pair(lo,hi);
}

double full_spectrum_anchor_radius(
      const TaggedRoot& root,const vector<TaggedRoot>& roots,
      const vector<double>& bounds)
{
   double distance=2.0e-6*(1.0+abs(root.u2));
   const double coincident_tolerance=
         2.0e-13*(1.0+abs(root.u2));
   for (unsigned int k=0;k<roots.size();k++) {
      const double candidate=abs(roots[k].u2-root.u2);
      if (candidate>coincident_tolerance)
         distance=min(distance,0.4*candidate);
   }
   for (unsigned int k=0;k<bounds.size();k++) {
      const double candidate=abs(bounds[k]-root.u2);
      if (candidate>coincident_tolerance)
         distance=min(distance,0.4*candidate);
   }
   if (distance<=64.0*numeric_limits<double>::epsilon()*
         (1.0+abs(root.u2)))
      throw runtime_error("DD anchor window is too narrow");
   return distance;
}

double local_determinant_confirmation(
      const TaggedRoot& root,const vector<TaggedRoot>& roots,
      const vector<double>& bounds,const Config& config,
      const vector<State>& states,const SymmetryBlock& block,
      unsigned int samples)
{
   const pair<double,double> window=root_window(root,roots,bounds);
   const double margin=2.0e-12*(1.0+abs(root.u2));
   const double lo=window.first+margin;
   const double hi=window.second-margin;
   if (!(lo<root.u2 && root.u2<hi))
      throw runtime_error("invalid local root window");
   double radius=1.0e-10*(1.0+abs(root.u2));
   for (int expansion=0;expansion<28;expansion++) {
      const double left=max(lo,root.u2-radius);
      const double right=min(hi,root.u2+radius);
      const double fleft=determinant_residual(
            left,config,states,block);
      const double fright=determinant_residual(
            right,config,states,block);
      if (isfinite(fleft) && isfinite(fright) &&
          fleft*fright<=0.0 && fleft!=fright)
         return bisect_determinant(
               left,right,config,states,block);
      radius*=2.0;
   }

   double previous_x=lo;
   double previous_f=determinant_residual(lo,config,states,block);
   double best_root=numeric_limits<double>::quiet_NaN();
   double best_distance=numeric_limits<double>::infinity();
   for (unsigned int sample=1;sample<=samples;sample++) {
      const double x=lo+(hi-lo)*double(sample)/double(samples);
      const double f=determinant_residual(x,config,states,block);
      if (isfinite(previous_f) && isfinite(f) &&
          previous_f*f<=0.0 && previous_f!=f) {
         const double candidate=bisect_determinant(
               previous_x,x,config,states,block);
         if (abs(candidate-root.u2)<best_distance) {
            best_root=candidate;
            best_distance=abs(candidate-root.u2);
         }
      }
      previous_x=x;
      previous_f=f;
   }
   if (isfinite(best_root)) return best_root;

   // Even-multiplicity roots touch zero without a determinant sign change.
   const double half_width=min(root.u2-lo,hi-root.u2);
   const double minimum_radius=0.45*half_width;
   double minimum_lo=root.u2-minimum_radius;
   double minimum_hi=root.u2+minimum_radius;
   const double ratio=0.5*(sqrt(5.0)-1.0);
   double x1=minimum_hi-ratio*(minimum_hi-minimum_lo);
   double x2=minimum_lo+ratio*(minimum_hi-minimum_lo);
   double f1=abs(determinant_residual(x1,config,states,block));
   double f2=abs(determinant_residual(x2,config,states,block));
   for (int iteration=0;iteration<160;iteration++) {
      if (f1>f2) {
         minimum_lo=x1;
         x1=x2;
         f1=f2;
         x2=minimum_lo+ratio*(minimum_hi-minimum_lo);
         f2=abs(determinant_residual(x2,config,states,block));
      }
      else {
         minimum_hi=x2;
         x2=x1;
         f2=f1;
         x1=minimum_hi-ratio*(minimum_hi-minimum_lo);
         f1=abs(determinant_residual(x1,config,states,block));
      }
      if (abs(minimum_hi-minimum_lo)<
          8.0*numeric_limits<double>::epsilon()*
          max(1.0,abs(0.5*(minimum_hi+minimum_lo)))) break;
   }
   const double minimum=(f1<f2) ? x1 : x2;
   const double minimum_value=min(f1,f2);
   if (!isfinite(minimum_value) || minimum_value>1.0e-10)
      throw runtime_error(
            "local determinant rescan did not confirm eigenflow root");
   return minimum;
}

double golden_svd_minimum(double lo,double hi,const Config& config,
                          const vector<State>& states,
                          const SymmetryBlock& block)
{
   const double ratio=0.5*(sqrt(5.0)-1.0);
   double x1=hi-ratio*(hi-lo);
   double x2=lo+ratio*(hi-lo);
   double f1=normalized_sigma(x1,config,states,block);
   double f2=normalized_sigma(x2,config,states,block);
   for (int iteration=0;iteration<160;iteration++) {
      if (f1>f2) {
         lo=x1;
         x1=x2;
         f1=f2;
         x2=lo+ratio*(hi-lo);
         f2=normalized_sigma(x2,config,states,block);
      }
      else {
         hi=x2;
         x2=x1;
         f2=f1;
         x1=hi-ratio*(hi-lo);
         f1=normalized_sigma(x1,config,states,block);
      }
      if (abs(hi-lo)<8.0*numeric_limits<double>::epsilon()*
            max(1.0,abs(0.5*(hi+lo)))) break;
   }
   return (f1<f2) ? x1 : x2;
}

RootChecks check_root(const TaggedRoot& root,
                      const vector<TaggedRoot>& selected_roots,
                      const vector<double>& bounds,
                      const vector<double>& coarse_roots,
                      const Config& config,const vector<State>& states,
                      const SymmetryBlock& block)
{
   RootChecks result;
   result.coarse_determinant_match=false;
   for (unsigned int k=0;k<coarse_roots.size();k++)
      if (abs(coarse_roots[k]-root.u2)<1.0e-9)
         result.coarse_determinant_match=true;
   result.determinant_u2=local_determinant_confirmation(
         root,selected_roots,bounds,config,states,block,
         config.rescan_points);
   result.determinant_delta=abs(result.determinant_u2-root.u2);
   result.rescan_match=!result.coarse_determinant_match &&
         result.determinant_delta<=1.0e-9;

   const pair<double,double> window=root_window(
         root,selected_roots,bounds);
   const double half_width=min(root.u2-window.first,
                               window.second-root.u2);
   const double radius=min(0.45*half_width,
         max(2.0e-7*(1.0+abs(root.u2)),
             16.0*result.determinant_delta));
   result.svd_u2=golden_svd_minimum(
         root.u2-radius,root.u2+radius,config,states,block);
   result.svd_delta=abs(result.svd_u2-root.u2);
   result.sigma_ratio=normalized_sigma(
         result.svd_u2,config,states,block);
   return result;
}

string format_dd(const LuscherologyDDReal& value,
                 unsigned int digits=31)
{
   mpfr_t result,low;
   mpfr_init2(result,128);
   mpfr_init2(low,128);
   mpfr_set_d(result,value.high,MPFR_RNDN);
   mpfr_set_d(low,value.low,MPFR_RNDN);
   mpfr_add(result,result,low,MPFR_RNDN);
   char* buffer=0;
   if (mpfr_asprintf(&buffer,"%.*Rg",int(digits),result)<0 ||
       buffer==0) throw runtime_error("could not format DD value");
   const string text(buffer);
   mpfr_free_str(buffer);
   mpfr_clear(low);
   mpfr_clear(result);
   return text;
}

double dd_as_double(const LuscherologyDDReal& value)
{
   return value.high+value.low;
}

bool write_all(int descriptor,const void* input,size_t bytes)
{
   const char* data=static_cast<const char*>(input);
   while (bytes>0) {
      const ssize_t written=write(descriptor,data,bytes);
      if (written<0 && errno==EINTR) continue;
      if (written<=0) return false;
      data+=written;
      bytes-=size_t(written);
   }
   return true;
}

bool read_all(int descriptor,void* output,size_t bytes)
{
   char* data=static_cast<char*>(output);
   while (bytes>0) {
      const ssize_t received=read(descriptor,data,bytes);
      if (received<0 && errno==EINTR) continue;
      if (received<=0) return false;
      data+=received;
      bytes-=size_t(received);
   }
   return true;
}

void configure_dd(const Config& config,const vector<State>& states,
                  const vector<SymmetryBlock>& blocks)
{
   const LuscherologyDDReal L=dd_real_from_string(config.L.text);
   const LuscherologyDDReal m1=dd_real_from_string(config.m1.text);
   const LuscherologyDDReal m2=dd_real_from_string(config.m2.text);
   const LuscherologyDDReal hbarc=dd_real_from_string(config.hbarc.text);
   int channel_J[LUSCHEROLOGY_MAX_CHANNELS]={0};
   int channel_S[LUSCHEROLOGY_MAX_CHANNELS]={0};
   int channel_l[LUSCHEROLOGY_MAX_CHANNELS]={0};
   int diagonal_counts[LUSCHEROLOGY_MAX_CHANNELS]={0};
   vector<double> diagonal_coefficients(
         2*LUSCHEROLOGY_MAX_COEFFICIENTS*
         LUSCHEROLOGY_MAX_CHANNELS,0.0);
   for (unsigned int channel=0;channel<config.channels.size();channel++) {
      channel_J[channel]=config.channels[channel].J;
      channel_S[channel]=config.channels[channel].S;
      channel_l[channel]=config.channels[channel].l;
      diagonal_counts[channel]=int(
            config.channels[channel].coefficients.size());
      for (unsigned int coefficient=0;
           coefficient<config.channels[channel].coefficients.size();
           coefficient++) {
         const LuscherologyDDReal value=dd_real_from_string(
               config.channels[channel].coefficients[coefficient].text);
         const int offset=2*(int(channel)*
               LUSCHEROLOGY_MAX_COEFFICIENTS+int(coefficient));
         diagonal_coefficients[offset]=value.high;
         diagonal_coefficients[offset+1]=value.low;
      }
   }
   int coupling_first[LUSCHEROLOGY_MAX_COUPLINGS]={0};
   int coupling_second[LUSCHEROLOGY_MAX_COUPLINGS]={0};
   int coupling_counts[LUSCHEROLOGY_MAX_COUPLINGS]={0};
   vector<double> coupling_coefficients(
         2*LUSCHEROLOGY_MAX_COEFFICIENTS*
         LUSCHEROLOGY_MAX_COUPLINGS,0.0);
   for (unsigned int coupling=0;
        coupling<config.couplings.size();coupling++) {
      coupling_first[coupling]=config.couplings[coupling].first;
      coupling_second[coupling]=config.couplings[coupling].second;
      coupling_counts[coupling]=int(
            config.couplings[coupling].coefficients.size());
      for (unsigned int coefficient=0;
           coefficient<config.couplings[coupling].coefficients.size();
           coefficient++) {
         const LuscherologyDDReal value=dd_real_from_string(
               config.couplings[coupling].coefficients[coefficient].text);
         const int offset=2*(int(coupling)*
               LUSCHEROLOGY_MAX_COEFFICIENTS+int(coefficient));
         coupling_coefficients[offset]=value.high;
         coupling_coefficients[offset+1]=value.low;
      }
   }
   int block_dimensions[LUSCHEROLOGY_MAX_BLOCKS]={0};
   vector<double> basis(4*LUSCHEROLOGY_MAX_FULL_DIMENSION*
         LUSCHEROLOGY_MAX_FULL_DIMENSION*
         LUSCHEROLOGY_MAX_BLOCKS,0.0);
   for (unsigned int block=0;block<blocks.size();block++) {
      block_dimensions[block]=int(blocks[block].basis.size());
      for (unsigned int col=0;col<blocks[block].basis.size();col++)
         for (unsigned int row=0;row<states.size();row++) {
            const int offset=4*(int(block)*
                  LUSCHEROLOGY_MAX_FULL_DIMENSION*
                  LUSCHEROLOGY_MAX_FULL_DIMENSION+
                  int(col)*LUSCHEROLOGY_MAX_FULL_DIMENSION+int(row));
            basis[offset]=real(blocks[block].basis[col][row]);
            basis[offset+2]=imag(blocks[block].basis[col][row]);
         }
   }
   int status=0;
   luscherology_configure_dd_c(
         &status,config.dx,config.dy,config.dz,
         reinterpret_cast<const double*>(&L),
         reinterpret_cast<const double*>(&m1),
         reinterpret_cast<const double*>(&m2),
         reinterpret_cast<const double*>(&hbarc),
         int(config.channels.size()),channel_J,channel_S,channel_l,
         diagonal_counts,&diagonal_coefficients[0],
         int(config.couplings.size()),coupling_first,coupling_second,
         coupling_counts,&coupling_coefficients[0],
         int(blocks.size()),block_dimensions,&basis[0]);
   if (status!=0) {
      ostringstream message;
      message << "coupled DDFUN configuration failed with status "
              << status;
      throw runtime_error(message.str());
   }
}

double dd_matrix_relative_difference(
      double u2,const Config& config,const vector<State>& states)
{
   const ComplexMatrix dp=quantization_matrix(u2,config,states);
   vector<double> output(4*LUSCHEROLOGY_MAX_FULL_DIMENSION*
         LUSCHEROLOGY_MAX_FULL_DIMENSION,0.0);
   const double u2_components[2]={u2,0.0};
   int dimension=0,status=0;
   luscherology_full_matrix_dd_c(
         &output[0],u2_components,&dimension,&status);
   if (status!=0 || dimension!=int(states.size()))
      return numeric_limits<double>::infinity();
   double maximum_difference=0.0,maximum_scale=0.0;
   for (int row=0;row<dimension;row++)
      for (int col=0;col<dimension;col++) {
         const int offset=4*(row*
               LUSCHEROLOGY_MAX_FULL_DIMENSION+col);
         const Complex dd(output[offset]+output[offset+1],
                          output[offset+2]+output[offset+3]);
         const Complex dp_value=dp[dimension*row+col];
         maximum_difference=max(maximum_difference,abs(dd-dp_value));
         maximum_scale=max(maximum_scale,max(abs(dd),abs(dp_value)));
      }
   return maximum_difference/(1.0+maximum_scale);
}

void validate_config(Config& config)
{
   if (config.L.value<=0.0 || config.m1.value<=0.0 ||
       config.m2.value<=0.0 || config.hbarc.value<=0.0)
      throw invalid_argument("length, masses, and hbarc must be positive");
   if (config.channels.empty()) throw invalid_argument(
         "at least one (J,S,l) channel is required");
   set<array<int,3> > quantum_numbers;
   int dimension=0;
   for (unsigned int index=0;index<config.channels.size();index++) {
      const Channel& channel=config.channels[index];
      if (channel.J<0 || channel.J>LUSCHEROLOGY_MAX_J ||
          channel.S<0 || channel.S>LUSCHEROLOGY_MAX_SPIN ||
          channel.l<0 || channel.l>LUSCHEROLOGY_MAX_L)
         throw invalid_argument("supported integer J, S, and l are 0 to 6");
      if (channel.J<abs(channel.l-channel.S) ||
          channel.J>channel.l+channel.S)
         throw invalid_argument("channel violates angular-momentum triangle");
      const array<int,3> numbers={{channel.J,channel.S,channel.l}};
      if (!quantum_numbers.insert(numbers).second)
         throw invalid_argument("(J,S,l) channels must be unique");
      if (channel.coefficients.empty() ||
          channel.coefficients.size()>LUSCHEROLOGY_MAX_COEFFICIENTS)
         throw invalid_argument(
               "each channel supports 1 to 8 diagonal coefficients");
      dimension+=2*channel.J+1;
   }
   if (config.channels.size()>LUSCHEROLOGY_MAX_CHANNELS ||
       dimension>LUSCHEROLOGY_MAX_FULL_DIMENSION)
      throw invalid_argument("coupled-channel basis is too large");
   set<pair<int,int> > coupling_pairs;
   for (unsigned int index=0;index<config.couplings.size();index++) {
      Coupling& coupling=config.couplings[index];
      if (coupling.first>coupling.second)
         swap(coupling.first,coupling.second);
      if (coupling.first<0 || coupling.second<0 ||
          coupling.first==coupling.second ||
          coupling.second>=int(config.channels.size()))
         throw invalid_argument("coupling channel index is invalid");
      if (!coupling_pairs.insert(
            make_pair(coupling.first,coupling.second)).second)
         throw invalid_argument("physical coupling pairs must be unique");
      const Channel& first=config.channels[coupling.first];
      const Channel& second=config.channels[coupling.second];
      if (first.J!=second.J)
         throw invalid_argument(
               "physical couplings require equal J");
      if ((first.l-second.l)%2!=0)
         throw invalid_argument(
               "physical couplings require equal orbital parity");
      if (coupling.coefficients.empty() ||
          coupling.coefficients.size()>LUSCHEROLOGY_MAX_COEFFICIENTS)
         throw invalid_argument(
               "each coupling supports 1 to 8 coefficients");
   }
   if (config.couplings.size()>LUSCHEROLOGY_MAX_COUPLINGS)
      throw invalid_argument("too many physical couplings");
   if (config.requested_levels<1 || config.scan_points<16 ||
       config.rescan_points<32 || config.dd_threads<1)
      throw invalid_argument("invalid level, scan, rescan, or thread count");
   if (!isfinite(config.u2_max))
      config.u2_max=max(20.0,2.0*double(config.requested_levels));
   const double physical_min=-sqr(
         min(config.m1.value,config.m2.value)/config.hbarc.value)/
         sqr(2.0*pi/config.L.value);
   if (config.u2_min<=physical_min){
     //throw invalid_argument("u2-min is below the two-particle branch point, setting it to this value");
     cout << "u2-min is below the two-particle branch point, setting it to this value\n";
      config.u2_min=physical_min;
   }
   if (config.u2_max<=config.u2_min)
      throw invalid_argument("u2-max must exceed u2-min");
}

void print_usage(const char* program)
{
   cout << "Usage: " << program << " [options]\n"
        << "  --boost dx dy dz\n"
        << "  --channel J,S,l:c0,c1,...   repeatable; zero-based IDs\n"
        << "  --coupling i,j:c0,c1,...    symmetric Ktilde^-1 entry\n"
        << "  --L fm --m1 GeV --m2 GeV --hbarc GeV_fm\n"
        << "  --nlevels N --u2-min value --u2-max value\n"
        << "  --scan-points N --rescan-points N"
        << "   defaults: 250, 2048\n"
        << "  --zeta-abstol value --zeta-reltol value\n"
        << "  --dd-workers N --dp-only   default isolated DD workers: 4\n"
        << "  --dd-threads N             legacy alias for --dd-workers\n"
        << "\nPolynomial conventions:\n"
        << "  channel diagonal numerator:"
        << " p^(2l+1) cot(delta_l) = sum_n c_n p^(2n)\n"
        << "  coupling: direct real Ktilde^-1_ij = sum_n c_n p^(2n)\n"
        << " NOTE: the off-diagonal terms are barrier removed K^{-1} elements here"
        << "\nScope:\n"
        << "  one two-particle species, integer J/S/l <= 6\n"
        << "  physical couplings connect channels with equal J and parity\n"
        << "  all finite-volume partial-wave mixing is retained\n";
}

Config parse_arguments(int argc,char** argv)
{
   Config config;
   set_default_channels(config);
   bool custom_channels=false;
   for (int argument=1;argument<argc;argument++) {
      const string option=argv[argument];
      if (option=="--help" || option=="-h") {
         print_usage(argv[0]);
         exit(0);
      }
      else if (option=="--boost") {
         if (argument+3>=argc) throw invalid_argument(
               "--boost requires three integers");
         config.dx=stoi(argv[++argument]);
         config.dy=stoi(argv[++argument]);
         config.dz=stoi(argv[++argument]);
      }
      else if (option=="--channel") {
         if (++argument>=argc) throw invalid_argument(
               "--channel requires a specification");
         if (!custom_channels) {
            config.channels.clear();
            config.couplings.clear();
            custom_channels=true;
         }
         config.channels.push_back(parse_channel(argv[argument]));
      }
      else if (option=="--coupling") {
         if (++argument>=argc) throw invalid_argument(
               "--coupling requires a specification");
         config.couplings.push_back(parse_coupling(argv[argument]));
      }
      else if (option=="--L" || option=="--m1" || option=="--m2" ||
               option=="--hbarc") {
         if (++argument>=argc) throw invalid_argument(
               option+" requires a value");
         const ScalarInput value(argv[argument]);
         if (option=="--L") config.L=value;
         else if (option=="--m1") config.m1=value;
         else if (option=="--m2") config.m2=value;
         else config.hbarc=value;
      }
      else if (option=="--nlevels" || option=="--scan-points" ||
               option=="--rescan-points" || option=="--dd-threads" ||
               option=="--dd-workers") {
         if (++argument>=argc) throw invalid_argument(
               option+" requires a value");
         const unsigned long value=strtoul(argv[argument],0,10);
         if (option=="--nlevels") config.requested_levels=value;
         else if (option=="--scan-points") config.scan_points=value;
         else if (option=="--rescan-points") config.rescan_points=value;
         else config.dd_threads=value;
      }
      else if (option=="--u2-min" || option=="--u2-max" ||
               option=="--zeta-abstol" || option=="--zeta-reltol") {
         if (++argument>=argc) throw invalid_argument(
               option+" requires a value");
         const double value=stod(argv[argument]);
         if (option=="--u2-min") config.u2_min=value;
         else if (option=="--u2-max") config.u2_max=value;
         else if (option=="--zeta-abstol")
            config.zeta_absolute_tolerance=value;
         else config.zeta_relative_tolerance=value;
      }
      else if (option=="--dp-only") {
         config.dd_enabled=false;
      }
      else {
         throw invalid_argument("unknown option: "+option);
      }
   }
   validate_config(config);
   return config;
}

}  // namespace

int main(int argc,char** argv)
{
   try {
      Config config=parse_arguments(argc,argv);
      setZetaRGLTolerances(
            config.zeta_absolute_tolerance,
            config.zeta_relative_tolerance);
      const vector<State> states=make_states(config);
      string group_name;
      double unused_commutator=0.0;
      const vector<SymmetryBlock> blocks=make_symmetry_blocks(
            config,states,group_name,unused_commutator);
      const vector<double> bounds=search_bounds(config);
      const pair<double,double> positive_defects=
            matrix_invariance_defects(0.4,config,states);
      const pair<double,double> negative_defects=
            matrix_invariance_defects(-1.0,config,states);
      const double positive_parity_mixing=
            even_odd_mixing_ratio(0.4,config,states);
      const double negative_parity_mixing=
            even_odd_mixing_ratio(-1.0,config,states);
      if (max(max(positive_defects.first,positive_defects.second),
              max(negative_defects.first,negative_defects.second))>1.0e-9)
         {
            ostringstream message;
            message << setprecision(16)
                    << "barrier-scaled matrix check failed: positive "
                    << positive_defects.first << ","
                    << positive_defects.second << " negative "
                    << negative_defects.first << ","
                    << negative_defects.second;
            throw runtime_error(message.str());
         }

      unsigned int covered_intervals=0;
      const vector<TaggedRoot> all_eigen_roots=eigenflow_roots(
            config,states,blocks,bounds,covered_intervals);
      if (all_eigen_roots.size()<config.requested_levels)
         throw runtime_error("search range contains only "+
               to_string(all_eigen_roots.size())+" roots; requested "+
               to_string(config.requested_levels)+
               ". Increase u2-max or scan-points");
      const vector<double> covered_bounds(
            bounds.begin(),bounds.begin()+covered_intervals+1);
      vector<vector<double> > coarse_roots(blocks.size());
      for (unsigned int block=0;block<blocks.size();block++)
         coarse_roots[block]=coarse_determinant_roots(
               config,states,blocks[block],covered_bounds);
      vector<TaggedRoot> roots(
            all_eigen_roots.begin(),
            all_eigen_roots.begin()+config.requested_levels);

      vector<RootChecks> checks;
      for (unsigned int level=0;level<roots.size();level++) {
         const TaggedRoot& root=roots[level];
         RootChecks check=check_root(
               root,all_eigen_roots,bounds,coarse_roots[root.block],
               config,states,blocks[root.block]);
         // A coarse method may miss a narrow root.  It is a disagreement only
         // if its targeted refinement around the independently located root
         // also fails to reproduce that root.
         if (check.determinant_delta>1.0e-9 ||
             check.svd_delta>2.0e-9 ||
             check.sigma_ratio>1.0e-9) {
            ostringstream message;
            message << setprecision(16)
                    << "three-method disagreement at u2=" << root.u2
                    << " irrep=" << blocks[root.block].name
                    << " determinant_delta=" << check.determinant_delta
                    << " svd_delta=" << check.svd_delta
                    << " normalized_sigma=" << check.sigma_ratio;
            throw runtime_error(message.str());
         }
         checks.push_back(check);
      }

      vector<DDRootResult> dd_roots;
      double maximum_dd_matrix_difference=0.0;
      double maximum_dd_root_shift=0.0;
      if (config.dd_enabled) {
         configure_dd(config,states,blocks);
         LuscherologyDDReal warmup_real={0.0,0.0};
         LuscherologyDDReal warmup_imag={0.0,0.0};
         int warmup_status=0;
         evaluateLuscherologyDeterminantDD(
               roots.front().u2,roots.front().block,
               warmup_real,warmup_imag,warmup_status);
         if (warmup_status!=0) throw runtime_error(
               "coupled DDFUN cache warm-up failed");
         for (unsigned int level=0;level<roots.size();level++) {
            const double difference=dd_matrix_relative_difference(
                  roots[level].u2,config,states);
            if (!isfinite(difference) || difference>1.0e-10)
               throw runtime_error(
                     "DDFUN and DP full matrices disagree at a root");
            maximum_dd_matrix_difference=max(
                  maximum_dd_matrix_difference,difference);
         }

         dd_roots.resize(roots.size());
         const unsigned int workers=min(
               config.dd_threads,unsigned(roots.size()));
         for (unsigned int batch=0;batch<roots.size();batch+=workers) {
            const unsigned int batch_size=min(
                  workers,unsigned(roots.size())-batch);
            vector<int> descriptors(batch_size,-1);
            vector<pid_t> children(batch_size,-1);
            for (unsigned int worker=0;worker<batch_size;worker++) {
               int pipe_descriptors[2];
               if (pipe(pipe_descriptors)!=0)
                  throw runtime_error("could not create DD worker pipe");
               const unsigned int level=batch+worker;
               const double radius=full_spectrum_anchor_radius(
                     roots[level],all_eigen_roots,bounds);
               const pid_t child=fork();
               if (child<0) {
                  close(pipe_descriptors[0]);
                  close(pipe_descriptors[1]);
                  throw runtime_error("could not create DD worker process");
               }
               if (child==0) {
                  close(pipe_descriptors[0]);
                  DDPipeResult result;
                  result.level=level;
                  result.root.value=refineLuscherologyRootDD(
                        roots[level].u2,radius,roots[level].block,
                        blocks[roots[level].block].irrep_dimension,
                        result.root.status);
                  const bool sent=write_all(
                        pipe_descriptors[1],&result,sizeof(result));
                  close(pipe_descriptors[1]);
                  _exit(sent ? 0 : 2);
               }
               close(pipe_descriptors[1]);
               descriptors[worker]=pipe_descriptors[0];
               children[worker]=child;
            }
            for (unsigned int worker=0;worker<batch_size;worker++) {
               DDPipeResult result;
               const bool received=read_all(
                     descriptors[worker],&result,sizeof(result));
               close(descriptors[worker]);
               int child_status=0;
               const pid_t waited=waitpid(
                     children[worker],&child_status,0);
               if (!received || waited!=children[worker] ||
                   !WIFEXITED(child_status) ||
                   WEXITSTATUS(child_status)!=0 ||
                   result.level>=dd_roots.size())
                  throw runtime_error("isolated DD worker failed");
               dd_roots[result.level]=result.root;
            }
         }
         for (unsigned int level=0;level<roots.size();level++) {
            if (dd_roots[level].status!=0) {
               ostringstream message;
               message << "DDFUN refinement failed for level "
                       << level+1 << " with status "
                       << dd_roots[level].status;
               throw runtime_error(message.str());
            }
            const double refined=dd_as_double(dd_roots[level].value.u2);
            maximum_dd_root_shift=max(
                  maximum_dd_root_shift,abs(refined-roots[level].u2));
            unsigned int nearest=level;
            double nearest_distance=numeric_limits<double>::infinity();
            for (unsigned int candidate=0;
                 candidate<all_eigen_roots.size();candidate++) {
               if (all_eigen_roots[candidate].block!=
                   roots[level].block) continue;
               const double distance=abs(
                     refined-all_eigen_roots[candidate].u2);
               if (distance<nearest_distance) {
                  nearest_distance=distance;
                  nearest=candidate;
               }
            }
            unsigned int anchor_index=0;
            while (anchor_index<all_eigen_roots.size() &&
                   !(all_eigen_roots[anchor_index].block==
                         roots[level].block &&
                     all_eigen_roots[anchor_index].u2==
                         roots[level].u2))
               anchor_index++;
            if (nearest!=anchor_index) throw runtime_error(
                  "DDFUN refinement left its same-irrep DP anchor window");
         }
      }

      cout << setprecision(16);
      cout << "# Generic coupled finite-volume two-particle spectrum\n";
      cout << "# boost=(" << config.dx << "," << config.dy << ","
           << config.dz << ") little_group=" << group_name << "\n";
      cout << "# L_fm=" << config.L.text
           << " m1_GeV=" << config.m1.text
           << " m2_GeV=" << config.m2.text
           << " hbarc_GeV_fm=" << config.hbarc.text << "\n";
      cout << "# diagonal convention: p^(2l+1) cot(delta_l)"
           << " = sum_n c_n p^(2n); couplings are direct Ktilde^-1"
           << " polynomials\n";
      for (unsigned int channel=0;channel<config.channels.size();channel++) {
         cout << "# channel " << channel
              << " J=" << config.channels[channel].J
              << " S=" << config.channels[channel].S
              << " l=" << config.channels[channel].l
              << " diagonal_coefficients=";
         for (unsigned int coefficient=0;
              coefficient<config.channels[channel].coefficients.size();
              coefficient++)
            cout << (coefficient ? "," : "")
                 << config.channels[channel].coefficients[coefficient].text;
         cout << "\n";
      }
      for (unsigned int coupling=0;
           coupling<config.couplings.size();coupling++) {
         cout << "# coupling " << config.couplings[coupling].first
              << "," << config.couplings[coupling].second
              << " coefficients=";
         for (unsigned int coefficient=0;
              coefficient<config.couplings[coupling].coefficients.size();
              coefficient++)
            cout << (coefficient ? "," : "")
                 << config.couplings[coupling].coefficients[coefficient].text;
         cout << "\n";
      }
      cout << "# basis_dimension=" << states.size()
           << " blocks=" << blocks.size()
           << " requested_levels=" << config.requested_levels << "\n";
      cout << "# root_search_intervals=" << covered_intervals
           << " of " << bounds.size()-1
           << " covered_u2_max=" << covered_bounds.back()
           << " scan_points=" << config.scan_points
           << " rescan_points=" << config.rescan_points << "\n";
      cout << "# matrix_checks: positive_u2_hermiticity="
           << positive_defects.first
           << " positive_u2_little_group=" << positive_defects.second
           << " negative_u2_hermiticity=" << negative_defects.first
           << " negative_u2_little_group=" << negative_defects.second
           << "\n";
      cout << "# even_odd_mixing: positive_u2="
           << positive_parity_mixing
           << " negative_u2=" << negative_parity_mixing << "\n";
      for (unsigned int block=0;block<blocks.size();block++)
         cout << "# block " << block << " irrep=" << blocks[block].name
              << " row_dimension=" << blocks[block].basis.size()
              << " irrep_dimension=" << blocks[block].irrep_dimension
              << "\n";
      cout << "# DP methods: determinant sign scan plus local"
           << " sign/minimum rescan;"
           << " Hermitian eigenvalue flow plus Brent; SVD minimization\n";
      cout << "# DP acceptance: determinant_delta_u2<=1e-9"
           << " SVD_delta_u2<=2e-9"
           << " sigma_min/(1+sigma_max)<=1e-9\n";
      cout << "# DP consistency: all requested roots passed all three"
           << " methods; local rescans include even-multiplicity zeros\n";
      if (config.dd_enabled)
         cout << "# DDFUN enabled; maximum_relative_full_matrix_DP_DD="
              << maximum_dd_matrix_difference
              << " maximum_abs_DD_minus_DP_u2="
              << maximum_dd_root_shift
              << " isolated_dd_workers=" << min(config.dd_threads,
                                                unsigned(roots.size()))
              << "\n";
      else
         cout << "# DDFUN disabled by --dp-only\n";
      if (config.dd_enabled)
         cout << "# DDFUN refinement: basis-independent full-determinant"
              << " bisection for odd irrep dimension and minimization for"
              << " even irrep dimension; all roots stayed in their DP"
              << " anchor windows\n";

      cout << "# level irrep irrep_dimension dp_u2 p2_fm^-2"
           << " Ecm_GeV Elab_GeV determinant_delta_u2"
           << " svd_delta_u2 normalized_sigma coarse_det rescan";
      if (config.dd_enabled)
         cout << " dd_u2 dd_minus_dp_u2 dd_Ecm_GeV dd_Elab_GeV";
      cout << "\n";
      for (unsigned int level=0;level<roots.size();level++) {
         const TaggedRoot& root=roots[level];
         const double p2=sqr(2.0*pi/config.L.value)*root.u2;
         const double ecm=ecm_from_u2(root.u2,config);
         const double elab=elab_from_ecm(ecm,config);
         cout << level+1 << " " << blocks[root.block].name << " "
              << blocks[root.block].irrep_dimension << " "
              << root.u2 << " " << p2 << " "
              << ecm*config.hbarc.value << " "
              << elab*config.hbarc.value << " "
              << checks[level].determinant_delta << " "
              << checks[level].svd_delta << " "
              << checks[level].sigma_ratio << " "
              << (checks[level].coarse_determinant_match ? 1 : 0) << " "
              << (checks[level].rescan_match ? 1 : 0);
         if (config.dd_enabled) {
            const LuscherologyDDRoot& dd=dd_roots[level].value;
            cout << " " << format_dd(dd.u2)
                 << " " << setprecision(17)
                 << (dd_as_double(dd.u2)-root.u2)
                 << setprecision(16)
                 << " " << format_dd(dd.Ecm_GeV)
                 << " " << format_dd(dd.Elab_GeV);
         }
         cout << "\n";
      }
      return 0;
   }
   catch (const exception& error) {
      cerr << "luscherology_spectrum: "
           << error.what() << "\n";
      return 1;
   }
}
