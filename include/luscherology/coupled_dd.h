#ifndef LUSCHEROLOGY_DD_H
#define LUSCHEROLOGY_DD_H

enum
{
   LUSCHEROLOGY_MAX_L = 6,
   LUSCHEROLOGY_MAX_J = 6,
   LUSCHEROLOGY_MAX_SPIN = 6,
   LUSCHEROLOGY_MAX_CHANNELS = 12,
   LUSCHEROLOGY_MAX_COUPLINGS = 24,
   LUSCHEROLOGY_MAX_COEFFICIENTS = 8,
   LUSCHEROLOGY_MAX_FULL_DIMENSION = 96,
   LUSCHEROLOGY_MAX_BLOCKS = 24
};

struct LuscherologyDDReal
{
   double high;
   double low;
};

struct LuscherologyDDRoot
{
   LuscherologyDDReal u2;
   LuscherologyDDReal p2_fm_minus2;
   LuscherologyDDReal Ecm_GeV;
   LuscherologyDDReal Elab_GeV;
   LuscherologyDDReal gamma;
   LuscherologyDDReal determinant_real;
   LuscherologyDDReal determinant_imag;
};

extern "C" {
void luscherology_configure_dd_c(
    int* status, int dx, int dy, int dz,
    const double L_components[2], const double m1_components[2],
    const double m2_components[2], const double hbarc_components[2],
    int number_of_channels, const int channel_J[], const int channel_S[],
    const int channel_l[], const int diagonal_coefficient_counts[],
    const double diagonal_coefficients[], int number_of_couplings,
    const int coupling_first[], const int coupling_second[],
    const int coupling_coefficient_counts[],
    const double coupling_coefficients[], int number_of_blocks,
    const int block_dimensions[], const double block_basis_components[]);
void luscherology_refine_dd_c(
    double output[14], const double seed_components[2],
    const double radius_components[2], int block_index,
    int irrep_dimension, int* status);
void luscherology_determinant_dd_c(
    double output[4], const double u2_components[2],
    int block_index, int* status);
void luscherology_full_matrix_dd_c(
    double output[], const double u2_components[2], int* dimension,
    int* status);
}

inline LuscherologyDDRoot refineLuscherologyRootDD(
    double seed, double radius, int block_index, int irrep_dimension,
    int& status)
{
   const double seed_components[2] = {seed, 0.0};
   const double radius_components[2] = {radius, 0.0};
   LuscherologyDDRoot result;
   luscherology_refine_dd_c(
       reinterpret_cast<double*>(&result), seed_components,radius_components,
       block_index,irrep_dimension,&status);
   return result;
}

inline void evaluateLuscherologyDeterminantDD(
    double u2, int block_index, LuscherologyDDReal& real_part,
    LuscherologyDDReal& imaginary_part, int& status)
{
   const double u2_components[2] = {u2, 0.0};
   double output[4] = {0.0, 0.0, 0.0, 0.0};
   luscherology_determinant_dd_c(
       output, u2_components, block_index, &status);
   real_part.high = output[0];
   real_part.low = output[1];
   imaginary_part.high = output[2];
   imaginary_part.low = output[3];
}

#endif
