/*
    Copyright 2017 Zheyong Fan and GPUMD development team
    This file is part of GPUMD.
    GPUMD is free software: you can redistribute it and/or modify
    it under the terms of the GNU Lesser General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.
    GPUMD is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU Lesser General Public License for more details.
    You should have received a copy of the GNU Lesser General Public License
    along with GPUMD.  If not, see <https://www.gnu.org/licenses/>.
*/

/*----------------------------------------------------------------------------80
A CPU implementation of the neuroevolution potential (NEP)
Ref: Zheyong Fan et al., Neuroevolution machine learning potentials:
Combining high accuracy and low cost in atomistic simulations and application to
heat transport, Phys. Rev. B. 104, 104309 (2021).
------------------------------------------------------------------------------*/

#pragma once

#include <cmath>

namespace
{
const int MAX_NEURON = 120; // maximum number of neurons in the hidden layer
const int MN = 1000;        // maximum number of neighbors for one atom
const int NUM_OF_ABC = 80;  // 3 + 5 + 7 + 9 + 11 + 13 + 15 + 17 for L_max = 8
const int MAX_NUM_N = 17;   // basis_size_radial+1 = 16+1
const int MAX_DIM = 103;
const int MAX_DIM_ANGULAR = 90;
const double C3B[NUM_OF_ABC] = {
  0.238732414637843, 0.119366207318922, 0.119366207318922, 0.099471839432435, 0.596831036594608,
  0.596831036594608, 0.149207759148652, 0.149207759148652, 0.139260575205408, 0.104445431404056,
  0.104445431404056, 1.044454314040563, 1.044454314040563, 0.174075719006761, 0.174075719006761,
  0.011190581936149, 0.223811638722978, 0.223811638722978, 0.111905819361489, 0.111905819361489,
  1.566681471060845, 1.566681471060845, 0.195835183882606, 0.195835183882606, 0.013677377921960,
  0.102580334414698, 0.102580334414698, 2.872249363611549, 2.872249363611549, 0.119677056817148,
  0.119677056817148, 2.154187022708661, 2.154187022708661, 0.215418702270866, 0.215418702270866,
  0.004041043476943, 0.169723826031592, 0.169723826031592, 0.106077391269745, 0.106077391269745,
  0.424309565078979, 0.424309565078979, 0.127292869523694, 0.127292869523694, 2.800443129521260,
  2.800443129521260, 0.233370260793438, 0.233370260793438, 0.004662742473395, 0.004079899664221,
  0.004079899664221, 0.024479397985326, 0.024479397985326, 0.012239698992663, 0.012239698992663,
  0.538546755677165, 0.538546755677165, 0.134636688919291, 0.134636688919291, 3.500553911901575,
  3.500553911901575, 0.250039565135827, 0.250039565135827, 0.000082569397966, 0.005944996653579,
  0.005944996653579, 0.104037441437634, 0.104037441437634, 0.762941237209318, 0.762941237209318,
  0.114441185581398, 0.114441185581398, 5.950941650232678, 5.950941650232678, 0.141689086910302,
  0.141689086910302, 4.250672607309055, 4.250672607309055, 0.265667037956816, 0.265667037956816};
const double C4B[5] = {
  -0.007499480826664, -0.134990654879954, 0.067495327439977, 0.404971964639861, -0.809943929279723};
const double C5B[3] = {0.026596810706114, 0.053193621412227, 0.026596810706114};
const double C4B2[5] = {
  0.027493550848847, 0.164961305093080, -0.013746775424423, 0.041240326273270, 0.082480652546540};
const double C4B_123[7] = {
  -0.008418146349617, -0.016836292699234, -0.033672585398469, -0.042090731748086,
  -0.067345170796937, -0.084181463496172, -0.168362926992344};
const double C4B_233[10] = {
  0.008572620635186, 0.009644198214584, 0.019288396429168, 0.025717861905558, 0.026789439484956,
  0.032147327381947, 0.038576792858337, 0.128589309527790, 0.192883964291685, 0.321473273819474};
const double C4B_134[10] = {
  0.003645164295772, 0.004860219061029, 0.006075273826286, 0.018225821478859, 0.024301095305146,
  0.036451642957719, 0.042526916784005, 0.072903285915437, 0.085053833568010, 0.255161500704030};

const double Z_COEFFICIENT_1[2][2] = {{0.0, 1.0}, {1.0, 0.0}};

const double Z_COEFFICIENT_2[3][3] = {{-1.0, 0.0, 3.0}, {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}};

const double Z_COEFFICIENT_3[4][4] = {
  {0.0, -3.0, 0.0, 5.0}, {-1.0, 0.0, 5.0, 0.0}, {0.0, 1.0, 0.0, 0.0}, {1.0, 0.0, 0.0, 0.0}};

const double Z_COEFFICIENT_4[5][5] = {
  {3.0, 0.0, -30.0, 0.0, 35.0},
  {0.0, -3.0, 0.0, 7.0, 0.0},
  {-1.0, 0.0, 7.0, 0.0, 0.0},
  {0.0, 1.0, 0.0, 0.0, 0.0},
  {1.0, 0.0, 0.0, 0.0, 0.0}};

const double Z_COEFFICIENT_5[6][6] = {
  {0.0, 15.0, 0.0, -70.0, 0.0, 63.0}, {1.0, 0.0, -14.0, 0.0, 21.0, 0.0},
  {0.0, -1.0, 0.0, 3.0, 0.0, 0.0},    {-1.0, 0.0, 9.0, 0.0, 0.0, 0.0},
  {0.0, 1.0, 0.0, 0.0, 0.0, 0.0},     {1.0, 0.0, 0.0, 0.0, 0.0, 0.0}};

const double Z_COEFFICIENT_6[7][7] = {
  {-5.0, 0.0, 105.0, 0.0, -315.0, 0.0, 231.0}, {0.0, 5.0, 0.0, -30.0, 0.0, 33.0, 0.0},
  {1.0, 0.0, -18.0, 0.0, 33.0, 0.0, 0.0},      {0.0, -3.0, 0.0, 11.0, 0.0, 0.0, 0.0},
  {-1.0, 0.0, 11.0, 0.0, 0.0, 0.0, 0.0},       {0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0},
  {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}};

const double Z_COEFFICIENT_7[8][8] = {{0.0, -35.0, 0.0, 315.0, 0.0, -693.0, 0.0, 429.0},
                                      {-5.0, 0.0, 135.0, 0.0, -495.0, 0.0, 429.0, 0.0},
                                      {0.0, 15.0, 0.0, -110.0, 0.0, 143.0, 0.0, 0.0},
                                      {3.0, 0.0, -66.0, 0.0, 143.0, 0.0, 0.0, 0.0},
                                      {0.0, -3.0, 0.0, 13.0, 0.0, 0.0, 0.0, 0.0},
                                      {-1.0, 0.0, 13.0, 0.0, 0.0, 0.0, 0.0, 0.0},
                                      {0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
                                      {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}};

const double Z_COEFFICIENT_8[9][9] = {
  {35.0, 0.0, -1260.0, 0.0, 6930.0, 0.0, -12012.0, 0.0, 6435.0},
  {0.0, -35.0, 0.0, 385.0, 0.0, -1001.0, 0.0, 715.0, 0.0},
  {-1.0, 0.0, 33.0, 0.0, -143.0, 0.0, 143.0, 0.0, 0.0},
  {0.0, 3.0, 0.0, -26.0, 0.0, 39.0, 0.0, 0.0, 0.0},
  {1.0, 0.0, -26.0, 0.0, 65.0, 0.0, 0.0, 0.0, 0.0},
  {0.0, -1.0, 0.0, 5.0, 0.0, 0.0, 0.0, 0.0, 0.0},
  {-1.0, 0.0, 15.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
  {0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
  {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}};

const double K_C_SP = 14.399645; // 1/(4*PI*epsilon_0)
const double PI = 3.141592653589793;
const double PI_HALF = 1.570796326794897;
const int NUM_ELEMENTS = 94;
const std::string ELEMENTS[NUM_ELEMENTS] = {
  "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne", "Na", "Mg", "Al", "Si", "P",  "S",
  "Cl", "Ar", "K",  "Ca", "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge",
  "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
  "In", "Sn", "Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd",
  "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au", "Hg",
  "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U",  "Np", "Pu"};
double COVALENT_RADIUS[NUM_ELEMENTS] = {
  0.426667, 0.613333, 1.6,     1.25333, 1.02667, 1.0,     0.946667, 0.84,    0.853333, 0.893333,
  1.86667,  1.66667,  1.50667, 1.38667, 1.46667, 1.36,    1.32,     1.28,    2.34667,  2.05333,
  1.77333,  1.62667,  1.61333, 1.46667, 1.42667, 1.38667, 1.33333,  1.32,    1.34667,  1.45333,
  1.49333,  1.45333,  1.53333, 1.46667, 1.52,    1.56,    2.52,     2.22667, 1.96,     1.85333,
  1.76,     1.65333,  1.53333, 1.50667, 1.50667, 1.44,    1.53333,  1.64,    1.70667,  1.68,
  1.68,     1.64,     1.76,    1.74667, 2.78667, 2.34667, 2.16,     1.96,    2.10667,  2.09333,
  2.08,     2.06667,  2.01333, 2.02667, 2.01333, 2.0,     1.98667,  1.98667, 1.97333,  2.04,
  1.94667,  1.82667,  1.74667, 1.64,    1.57333, 1.54667, 1.48,     1.49333, 1.50667,  1.76,
  1.73333,  1.73333,  1.81333, 1.74667, 1.84,    1.89333, 2.68,     2.41333, 2.22667,  2.10667,
  2.02667,  2.04,     2.05333, 2.06667};

void complex_product(const double a, const double b, double& real_part, double& imag_part)
{
  const double real_temp = real_part;
  real_part = a * real_temp - b * imag_part;
  imag_part = a * imag_part + b * real_temp;
}

inline int get_c_index(
  const int type_index,
  const int n,
  const int k,
  const int n_max,
  const int basis_size,
  const int offset = 0)
{
  return offset + type_index * ((n_max + 1) * (basis_size + 1)) + n * (basis_size + 1) + k;
}

void apply_ann_one_layer(
  const int dim,
  const int num_neurons1,
  const double* w0,
  const double* b0,
  const double* w1,
  const double* b1,
  double* q,
  double& energy,
  double* energy_derivative,
  double* latent_space,
  bool need_B_projection,
  double* B_projection)
{
  for (int n = 0; n < num_neurons1; ++n) {
    double w0_times_q = 0.0;
    for (int d = 0; d < dim; ++d) {
      w0_times_q += w0[n * dim + d] * q[d];
    }
    double x1 = tanh(w0_times_q - b0[n]);
    double tan_der = 1.0 - x1 * x1;

    if (need_B_projection) {
      // calculate B_projection:
      // dE/dw0
      for (int d = 0; d < dim; ++d)
        B_projection[n * (dim + 2) + d] = tan_der * q[d] * w1[n];
      // dE/db0
      B_projection[n * (dim + 2) + dim] = -tan_der * w1[n];
      // dE/dw1
      B_projection[n * (dim + 2) + dim + 1] = x1;
    }

    latent_space[n] = w1[n] * x1; // also try x1
    energy += w1[n] * x1;
    for (int d = 0; d < dim; ++d) {
      double y1 = tan_der * w0[n * dim + d];
      energy_derivative[d] += w1[n] * y1;
    }
  }
  energy -= b1[0];
}

void apply_ann_one_layer_charge(
  const int N_des,
  const int N_neu,
  const double* w0,
  const double* b0,
  const double* w1,
  const double* b1,
  double* q,
  double& energy,
  double* energy_derivative,
  double& charge,
  double* charge_derivative)
{
  for (int n = 0; n < N_neu; ++n) {
    double w0_times_q = 0.0;
    for (int d = 0; d < N_des; ++d) {
      w0_times_q += w0[n * N_des + d] * q[d];
    }
    double x1 = tanh(w0_times_q - b0[n]);
    double tanh_der = 1.0 - x1 * x1;
    energy += w1[n] * x1;
    charge += w1[n + N_neu] * x1;
    for (int d = 0; d < N_des; ++d) {
      double y1 = tanh_der * w0[n * N_des + d];
      energy_derivative[d] += w1[n] * y1;
      charge_derivative[d] += w1[n + N_neu] * y1;
    }
  }
  energy -= b1[0];
}

void smooth_step_fc(const double x, const double t, const int smooth_cutoff, double& fc)
{
  if (smooth_cutoff == 2) {
    const double t2 = t * t;
    fc = (t2 * t) * (1.0 + x * (3.0 + 6.0 * x));
  } else if (smooth_cutoff == 3) {
    const double t2 = t * t;
    fc = (t2 * t2) * (1.0 + x * (4.0 + x * (10.0 + 20.0 * x)));
  } else if (smooth_cutoff == 4) {
    const double t2 = t * t;
    fc = (t2 * t2 * t) * (1.0 + x * (5.0 + x * (15.0 + x * (35.0 + 70.0 * x))));
  } else {
    fc = 0.5 * cos(PI * x) + 0.5;
  }
}

void smooth_step_fc_and_fcp(
  const double x,
  const double t,
  const double inv_len,
  const int smooth_cutoff,
  double& fc,
  double& fcp)
{
  if (smooth_cutoff == 2) {
    const double t2 = t * t;
    const double x2 = x * x;
    fc = (t2 * t) * (1.0 + x * (3.0 + 6.0 * x));
    fcp = -30.0 * (x2 * t2) * inv_len;
  } else if (smooth_cutoff == 3) {
    const double t2 = t * t;
    const double xt = x * t;
    fc = (t2 * t2) * (1.0 + x * (4.0 + x * (10.0 + 20.0 * x)));
    fcp = -140.0 * (xt * xt * xt) * inv_len;
  } else if (smooth_cutoff == 4) {
    const double t2 = t * t;
    const double xt = x * t;
    const double xt2 = xt * xt;
    fc = (t2 * t2 * t) * (1.0 + x * (5.0 + x * (15.0 + x * (35.0 + 70.0 * x))));
    fcp = -630.0 * (xt2 * xt2) * inv_len;
  } else {
    fc = 0.5 * cos(PI * x) + 0.5;
    fcp = -PI_HALF * sin(PI * x) * inv_len;
  }
}

void find_fc(double rc, double rcinv, double d12, double& fc, int smooth_cutoff = 1)
{
  if (d12 < rc) {
    double x = d12 * rcinv;
    double t = (rc - d12) * rcinv;
    smooth_step_fc(x, t, smooth_cutoff, fc);
  } else {
    fc = 0.0;
  }
}

void find_fc_and_fcp(
  double rc, double rcinv, double d12, double& fc, double& fcp, int smooth_cutoff = 1)
{
  if (d12 < rc) {
    double x = d12 * rcinv;
    double t = (rc - d12) * rcinv;
    smooth_step_fc_and_fcp(x, t, rcinv, smooth_cutoff, fc, fcp);
  } else {
    fc = 0.0;
    fcp = 0.0;
  }
}

void find_fc_and_fcp_zbl(
  double r1, double r2, double d12, double& fc, double& fcp, int smooth_cutoff = 1)
{
  if (d12 < r1) {
    fc = 1.0;
    fcp = 0.0;
  } else if (d12 < r2) {
    if (smooth_cutoff == 1) {
      double pi_factor = PI / (r2 - r1);
      fc = cos(pi_factor * (d12 - r1)) * 0.5 + 0.5;
      fcp = -sin(pi_factor * (d12 - r1)) * pi_factor * 0.5;
    } else {
      double inv_dr = 1.0 / (r2 - r1);
      double x = (d12 - r1) * inv_dr;
      double t = (r2 - d12) * inv_dr;
      smooth_step_fc_and_fcp(x, t, inv_dr, smooth_cutoff, fc, fcp);
    }
  } else {
    fc = 0.0;
    fcp = 0.0;
  }
}

void find_phi_and_phip_zbl(double a, double b, double x, double& phi, double& phip)
{
  double tmp = a * exp(-b * x);
  phi += tmp;
  phip -= b * tmp;
}

void find_f_and_fp_zbl(
  double zizj,
  double a_inv,
  double rc_inner,
  double rc_outer,
  double d12,
  double d12inv,
  double& f,
  double& fp,
  int smooth_cutoff = 1)
{
  double x = d12 * a_inv;
  f = fp = 0.0;
  double Zbl_para[8] = {0.18175, 3.1998, 0.50986, 0.94229, 0.28022, 0.4029, 0.02817, 0.20162};
  find_phi_and_phip_zbl(Zbl_para[0], Zbl_para[1], x, f, fp);
  find_phi_and_phip_zbl(Zbl_para[2], Zbl_para[3], x, f, fp);
  find_phi_and_phip_zbl(Zbl_para[4], Zbl_para[5], x, f, fp);
  find_phi_and_phip_zbl(Zbl_para[6], Zbl_para[7], x, f, fp);
  f *= zizj;
  fp *= zizj * a_inv;
  fp = fp * d12inv - f * d12inv * d12inv;
  f *= d12inv;
  double fc, fcp;
  find_fc_and_fcp_zbl(rc_inner, rc_outer, d12, fc, fcp, smooth_cutoff);
  fp = fp * fc + f * fcp;
  f *= fc;
}

void find_f_and_fp_zbl(
  double* zbl_para,
  double zizj,
  double a_inv,
  double d12,
  double d12inv,
  double& f,
  double& fp,
  int smooth_cutoff = 1)
{
  double x = d12 * a_inv;
  f = fp = 0.0;
  find_phi_and_phip_zbl(zbl_para[2], zbl_para[3], x, f, fp);
  find_phi_and_phip_zbl(zbl_para[4], zbl_para[5], x, f, fp);
  find_phi_and_phip_zbl(zbl_para[6], zbl_para[7], x, f, fp);
  find_phi_and_phip_zbl(zbl_para[8], zbl_para[9], x, f, fp);
  f *= zizj;
  fp *= zizj * a_inv;
  fp = fp * d12inv - f * d12inv * d12inv;
  f *= d12inv;
  double fc, fcp;
  find_fc_and_fcp_zbl(zbl_para[0], zbl_para[1], d12, fc, fcp, smooth_cutoff);
  fp = fp * fc + f * fcp;
  f *= fc;
}

void find_fn(const int n_max, const double rcinv, const double d12, const double fc12, double* fn)
{
  double x = 2.0 * (d12 * rcinv - 1.0) * (d12 * rcinv - 1.0) - 1.0;
  double half_fc12 = 0.5 * fc12;
  fn[0] = fc12;
  fn[1] = (x + 1.0) * half_fc12;
  double fn_m_minus_2 = 1.0;
  double fn_m_minus_1 = x;
  double tmp = 0.0;
  for (int m = 2; m <= n_max; ++m) {
    tmp = 2.0 * x * fn_m_minus_1 - fn_m_minus_2;
    fn_m_minus_2 = fn_m_minus_1;
    fn_m_minus_1 = tmp;
    fn[m] = (tmp + 1.0) * half_fc12;
  }
}

void find_fn_and_fnp(
  const int n_max,
  const double rcinv,
  const double d12,
  const double fc12,
  const double fcp12,
  double* fn,
  double* fnp)
{
  double d12_mul_rcinv = d12 * rcinv;
  double x = 2.0 * (d12_mul_rcinv - 1.0) * (d12_mul_rcinv - 1.0) - 1.0;
  fn[0] = fc12;
  fnp[0] = fcp12;
  fn[1] = (x + 1.0) * 0.5 * fc12;
  fnp[1] = 2.0 * (d12_mul_rcinv - 1.0) * rcinv * fc12 + (x + 1.0) * 0.5 * fcp12;
  double u0 = 1.0;
  double u1 = 2.0 * x;
  double u2;
  double fn_m_minus_2 = 1.0;
  double fn_m_minus_1 = x;
  for (int m = 2; m <= n_max; ++m) {
    double fn_tmp1 = 2.0 * x * fn_m_minus_1 - fn_m_minus_2;
    fn_m_minus_2 = fn_m_minus_1;
    fn_m_minus_1 = fn_tmp1;
    double fnp_tmp = m * u1;
    u2 = 2.0 * x * u1 - u0;
    u0 = u1;
    u1 = u2;

    double fn_tmp2 = (fn_tmp1 + 1.0) * 0.5;
    fnp[m] = (fnp_tmp * 2.0 * (d12 * rcinv - 1.0) * rcinv) * fc12 + fn_tmp2 * fcp12;
    fn[m] = fn_tmp2 * fc12;
  }
}

void get_f12_4body(
  const double d12,
  const double d12inv,
  const double fn,
  const double fnp,
  const double Fp,
  const double* s,
  const double* r12,
  double* f12)
{
  double fn_factor = Fp * fn;
  double fnp_factor = Fp * fnp * d12inv;
  double y20 = (3.0 * r12[2] * r12[2] - d12 * d12);

  // derivative wrt s[0]
  double tmp0 = C4B[0] * 3.0 * s[0] * s[0] + C4B[1] * (s[1] * s[1] + s[2] * s[2]) +
                C4B[2] * (s[3] * s[3] + s[4] * s[4]);
  double tmp1 = tmp0 * y20 * fnp_factor;
  double tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] - tmp2 * 2.0 * r12[0];
  f12[1] += tmp1 * r12[1] - tmp2 * 2.0 * r12[1];
  f12[2] += tmp1 * r12[2] + tmp2 * 4.0 * r12[2];

  // derivative wrt s[1]
  tmp0 = C4B[1] * s[0] * s[1] * 2.0 - C4B[3] * s[3] * s[1] * 2.0 + C4B[4] * s[2] * s[4];
  tmp1 = tmp0 * r12[0] * r12[2] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * r12[2];
  f12[1] += tmp1 * r12[1];
  f12[2] += tmp1 * r12[2] + tmp2 * r12[0];

  // derivative wrt s[2]
  tmp0 = C4B[1] * s[0] * s[2] * 2.0 + C4B[3] * s[3] * s[2] * 2.0 + C4B[4] * s[1] * s[4];
  tmp1 = tmp0 * r12[1] * r12[2] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0];
  f12[1] += tmp1 * r12[1] + tmp2 * r12[2];
  f12[2] += tmp1 * r12[2] + tmp2 * r12[1];

  // derivative wrt s[3]
  tmp0 = C4B[2] * s[0] * s[3] * 2.0 + C4B[3] * (s[2] * s[2] - s[1] * s[1]);
  tmp1 = tmp0 * (r12[0] * r12[0] - r12[1] * r12[1]) * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * 2.0 * r12[0];
  f12[1] += tmp1 * r12[1] - tmp2 * 2.0 * r12[1];
  f12[2] += tmp1 * r12[2];

  // derivative wrt s[4]
  tmp0 = C4B[2] * s[0] * s[4] * 2.0 + C4B[4] * s[1] * s[2];
  tmp1 = tmp0 * (2.0 * r12[0] * r12[1]) * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * 2.0 * r12[1];
  f12[1] += tmp1 * r12[1] + tmp2 * 2.0 * r12[0];
  f12[2] += tmp1 * r12[2];
}

void get_f12_5body(
  const double d12,
  const double d12inv,
  const double fn,
  const double fnp,
  const double Fp,
  const double* s,
  const double* r12,
  double* f12)
{
  double fn_factor = Fp * fn;
  double fnp_factor = Fp * fnp * d12inv;
  double s1_sq_plus_s2_sq = s[1] * s[1] + s[2] * s[2];

  // derivative wrt s[0]
  double tmp0 = C5B[0] * 4.0 * s[0] * s[0] * s[0] + C5B[1] * s1_sq_plus_s2_sq * 2.0 * s[0];
  double tmp1 = tmp0 * r12[2] * fnp_factor;
  double tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0];
  f12[1] += tmp1 * r12[1];
  f12[2] += tmp1 * r12[2] + tmp2;

  // derivative wrt s[1]
  tmp0 = C5B[1] * s[0] * s[0] * s[1] * 2.0 + C5B[2] * s1_sq_plus_s2_sq * s[1] * 4.0;
  tmp1 = tmp0 * r12[0] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2;
  f12[1] += tmp1 * r12[1];
  f12[2] += tmp1 * r12[2];

  // derivative wrt s[2]
  tmp0 = C5B[1] * s[0] * s[0] * s[2] * 2.0 + C5B[2] * s1_sq_plus_s2_sq * s[2] * 4.0;
  tmp1 = tmp0 * r12[1] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0];
  f12[1] += tmp1 * r12[1] + tmp2;
  f12[2] += tmp1 * r12[2];
}

void get_f12_4body_2(
  const double d12,
  const double d12inv,
  const double fn1,
  const double fnp1,
  const double fn2,
  const double fnp2,
  const double Fp,
  const double* s1,
  const double* s2,
  const double* r12,
  double* f12)
{
  double fn_factor = Fp * fn2;
  double fnp_factor = Fp * fnp2 * d12inv;

  // derivative wrt s2[0]
  double tmp0 = C4B2[0] * s1[0] * s1[0] + C4B2[2] * (s1[1] * s1[1] + s1[2] * s1[2]);
  double tmp1 = tmp0 * (3.0 * r12[2] * r12[2] - d12 * d12) * fnp_factor;
  double tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] - tmp2 * 2.0 * r12[0];
  f12[1] += tmp1 * r12[1] - tmp2 * 2.0 * r12[1];
  f12[2] += tmp1 * r12[2] + tmp2 * 4.0 * r12[2];

  // derivative wrt s2[1]
  tmp0 = C4B2[1] * s1[0] * s1[1];
  tmp1 = tmp0 * r12[0] * r12[2] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * r12[2];
  f12[1] += tmp1 * r12[1];
  f12[2] += tmp1 * r12[2] + tmp2 * r12[0];

  // derivative wrt s2[2]
  tmp0 = C4B2[1] * s1[0] * s1[2];
  tmp1 = tmp0 * r12[1] * r12[2] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0];
  f12[1] += tmp1 * r12[1] + tmp2 * r12[2];
  f12[2] += tmp1 * r12[2] + tmp2 * r12[1];

  // derivative wrt s2[3]
  tmp0 = C4B2[3] * (s1[1] * s1[1] - s1[2] * s1[2]);
  tmp1 = tmp0 * (r12[0] * r12[0] - r12[1] * r12[1]) * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * 2.0 * r12[0];
  f12[1] += tmp1 * r12[1] - tmp2 * 2.0 * r12[1];
  f12[2] += tmp1 * r12[2];

  // derivative wrt s2[4]
  tmp0 = C4B2[4] * s1[1] * s1[2];
  tmp1 = tmp0 * (2.0 * r12[0] * r12[1]) * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * 2.0 * r12[1];
  f12[1] += tmp1 * r12[1] + tmp2 * 2.0 * r12[0];
  f12[2] += tmp1 * r12[2];

  fn_factor = Fp * fn1;
  fnp_factor = Fp * fnp1 * d12inv;

  // derivative wrt s1[0]
  tmp0 = C4B2[0] * 2.0 * s1[0] * s2[0] + C4B2[1] * (s1[1] * s2[1] + s1[2] * s2[2]);
  tmp1 = tmp0 * r12[2] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0];
  f12[1] += tmp1 * r12[1];
  f12[2] += tmp1 * r12[2] + tmp2;

  // derivative wrt s1[1]
  tmp0 = C4B2[1] * s1[0] * s2[1] + C4B2[2] * s1[1] * s2[0] * 2.0 + C4B2[3] * s1[1] * s2[3] * 2.0 +
         C4B2[4] * s1[2] * s2[4];
  tmp1 = tmp0 * r12[0] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2;
  f12[1] += tmp1 * r12[1];
  f12[2] += tmp1 * r12[2];

  // derivative wrt s1[2]
  tmp0 = C4B2[1] * s1[0] * s2[2] + C4B2[2] * s1[2] * s2[0] * 2.0 - C4B2[3] * s1[2] * s2[3] * 2.0 +
         C4B2[4] * s1[1] * s2[4];
  tmp1 = tmp0 * r12[1] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0];
  f12[1] += tmp1 * r12[1] + tmp2;
  f12[2] += tmp1 * r12[2];
}

void get_f12_4body_123(
  const double d12,
  const double d12inv,
  const double fn1,
  const double fnp1,
  const double fn2,
  const double fnp2,
  const double fn3,
  const double fnp3,
  const double Fp,
  const double* s1,
  const double* s2,
  const double* s3,
  const double* r12,
  double* f12)
{
  // s1
  double fn_factor = Fp * fn1;
  double fnp_factor = Fp * fnp1 * d12inv;

  // derivative wrt s1[0]
  double tmp0 = C4B_123[5] * s3[3] * s2[3] + C4B_123[5] * s3[4] * s2[4] +
                C4B_123[4] * s3[2] * s2[2] + C4B_123[1] * s2[0] * s3[0] +
                C4B_123[4] * s2[1] * s3[1];
  double tmp1 = tmp0 * r12[2] * fnp_factor;
  double tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0];
  f12[1] += tmp1 * r12[1];
  f12[2] += tmp1 * r12[2] + tmp2;

  // derivative wrt s1[1]
  tmp0 = -C4B_123[0] * s3[2] * s2[4] + C4B_123[6] * s3[3] * s2[1] + C4B_123[6] * s3[4] * s2[2] +
         C4B_123[3] * s3[5] * s2[3] + C4B_123[3] * s3[6] * s2[4] - C4B_123[2] * s2[1] * s3[0] +
         C4B_123[1] * s2[0] * s3[1] - C4B_123[0] * s2[3] * s3[1];
  tmp1 = tmp0 * r12[0] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2;
  f12[1] += tmp1 * r12[1];
  f12[2] += tmp1 * r12[2];

  // derivative wrt s1[2]
  tmp0 = +C4B_123[6] * s3[4] * s2[1] - C4B_123[6] * s3[3] * s2[2] + C4B_123[3] * s3[6] * s2[3] -
         C4B_123[3] * s3[5] * s2[4] + C4B_123[1] * s3[2] * s2[0] + C4B_123[0] * s3[2] * s2[3] -
         C4B_123[2] * s2[2] * s3[0] - C4B_123[0] * s2[4] * s3[1];
  tmp1 = tmp0 * r12[1] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0];
  f12[1] += tmp1 * r12[1] + tmp2;
  f12[2] += tmp1 * r12[2];

  // s2
  fn_factor = Fp * fn2;
  fnp_factor = Fp * fnp2 * d12inv;

  // derivative wrt s2[0]
  tmp0 = C4B_123[1] * (s3[2] * s1[2] + s1[0] * s3[0] + s1[1] * s3[1]);
  tmp1 = tmp0 * (3.0 * r12[2] * r12[2] - d12 * d12) * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] - tmp2 * 2.0 * r12[0];
  f12[1] += tmp1 * r12[1] - tmp2 * 2.0 * r12[1];
  f12[2] += tmp1 * r12[2] + tmp2 * 4.0 * r12[2];

  // derivative wrt s2[1]
  tmp0 = C4B_123[6] * s3[4] * s1[2] + C4B_123[4] * s1[0] * s3[1] + C4B_123[6] * s1[1] * s3[3] -
         C4B_123[2] * s1[1] * s3[0];
  tmp1 = tmp0 * r12[0] * r12[2] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * r12[2];
  f12[1] += tmp1 * r12[1];
  f12[2] += tmp1 * r12[2] + tmp2 * r12[0];

  // derivative wrt s2[2]
  tmp0 = -C4B_123[6] * s3[3] * s1[2] + C4B_123[4] * s3[2] * s1[0] - C4B_123[2] * s1[2] * s3[0] +
         C4B_123[6] * s1[1] * s3[4];
  tmp1 = tmp0 * r12[1] * r12[2] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0];
  f12[1] += tmp1 * r12[1] + tmp2 * r12[2];
  f12[2] += tmp1 * r12[2] + tmp2 * r12[1];

  // derivative wrt s2[3]
  tmp0 = +C4B_123[5] * s1[0] * s3[3] + C4B_123[3] * s3[6] * s1[2] + C4B_123[0] * s3[2] * s1[2] +
         C4B_123[3] * s1[1] * s3[5] - C4B_123[0] * s1[1] * s3[1];
  tmp1 = tmp0 * (r12[0] * r12[0] - r12[1] * r12[1]) * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * 2.0 * r12[0];
  f12[1] += tmp1 * r12[1] - tmp2 * 2.0 * r12[1];
  f12[2] += tmp1 * r12[2];

  // derivative wrt s2[4]
  tmp0 = +C4B_123[5] * s1[0] * s3[4] - C4B_123[3] * s3[5] * s1[2] - C4B_123[0] * s3[2] * s1[1] -
         C4B_123[0] * s1[2] * s3[1] + C4B_123[3] * s1[1] * s3[6];
  tmp1 = tmp0 * (2.0 * r12[0] * r12[1]) * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * 2.0 * r12[1];
  f12[1] += tmp1 * r12[1] + tmp2 * 2.0 * r12[0];
  f12[2] += tmp1 * r12[2];

  // s3
  fn_factor = Fp * fn3;
  fnp_factor = Fp * fnp3 * d12inv;

  // derivative wrt s3[0]
  tmp0 = C4B_123[1] * s1[0] * s2[0] - C4B_123[2] * (s1[2] * s2[2] + s1[1] * s2[1]);
  tmp1 = tmp0 * (5.0 * r12[2] * r12[2] - 3.0 * d12 * d12) * r12[2] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] - tmp2 * 6.0 * r12[2] * r12[0];
  f12[1] += tmp1 * r12[1] - tmp2 * 6.0 * r12[2] * r12[1];
  f12[2] += tmp1 * r12[2] + tmp2 * (9.0 * r12[2] * r12[2] - 3.0 * d12 * d12);

  // derivative wrt s3[1]
  tmp0 = C4B_123[4] * s1[0] * s2[1] + C4B_123[1] * s1[1] * s2[0] -
         C4B_123[0] * (s1[2] * s2[4] + s1[1] * s2[3]);
  tmp1 = tmp0 * (5.0 * r12[2] * r12[2] - d12 * d12) * r12[0] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] +=
    tmp1 * r12[0] + tmp2 * (4.0 * r12[2] * r12[2] - 3.0 * r12[0] * r12[0] - r12[1] * r12[1]);
  f12[1] += tmp1 * r12[1] - tmp2 * (2.0 * r12[0] * r12[1]);
  f12[2] += tmp1 * r12[2] + tmp2 * (8.0 * r12[0] * r12[2]);

  // derivative wrt s3[2]
  tmp0 = C4B_123[4] * s1[0] * s2[2] + C4B_123[1] * s1[2] * s2[0] +
         C4B_123[0] * (s1[2] * s2[3] - s1[1] * s2[4]);
  tmp1 = tmp0 * (5.0 * r12[2] * r12[2] - d12 * d12) * r12[1] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] - tmp2 * (2.0 * r12[0] * r12[1]);
  f12[1] +=
    tmp1 * r12[1] + tmp2 * (4.0 * r12[2] * r12[2] - r12[0] * r12[0] - 3.0 * r12[1] * r12[1]);
  f12[2] += tmp1 * r12[2] + tmp2 * (8.0 * r12[1] * r12[2]);

  // derivative wrt s3[3]
  tmp0 = -C4B_123[6] * s1[2] * s2[2] + C4B_123[5] * s1[0] * s2[3] + C4B_123[6] * s1[1] * s2[1];
  tmp1 = tmp0 * (r12[0] * r12[0] - r12[1] * r12[1]) * r12[2] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * (2.0 * r12[0] * r12[2]);
  f12[1] += tmp1 * r12[1] - tmp2 * (2.0 * r12[1] * r12[2]);
  f12[2] += tmp1 * r12[2] + tmp2 * (r12[0] * r12[0] - r12[1] * r12[1]);

  // derivative wrt s3[4]
  tmp0 = C4B_123[6] * (s1[2] * s2[1] + s1[1] * s2[2]) + C4B_123[5] * s1[0] * s2[4];
  tmp1 = tmp0 * (2.0 * r12[0] * r12[1] * r12[2]) * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * (2.0 * r12[1] * r12[2]);
  f12[1] += tmp1 * r12[1] + tmp2 * (2.0 * r12[0] * r12[2]);
  f12[2] += tmp1 * r12[2] + tmp2 * (2.0 * r12[0] * r12[1]);

  // derivative wrt s3[5]
  tmp0 = C4B_123[3] * (-s1[2] * s2[4] + s1[1] * s2[3]);
  tmp1 = tmp0 * (r12[0] * r12[0] - 3.0 * r12[1] * r12[1]) * r12[0] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * (3.0 * (r12[0] * r12[0] - r12[1] * r12[1]));
  f12[1] += tmp1 * r12[1] - tmp2 * (6.0 * r12[0] * r12[1]);
  f12[2] += tmp1 * r12[2];

  // derivative wrt s3[6]
  tmp0 = C4B_123[3] * (s1[2] * s2[3] + s1[1] * s2[4]);
  tmp1 = tmp0 * (3.0 * r12[0] * r12[0] - r12[1] * r12[1]) * r12[1] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * (6.0 * r12[0] * r12[1]);
  f12[1] += tmp1 * r12[1] + tmp2 * (3.0 * (r12[0] * r12[0] - r12[1] * r12[1]));
  f12[2] += tmp1 * r12[2];
}

void get_f12_4body_233(
  const double d12,
  const double d12inv,
  const double fn2,
  const double fnp2,
  const double fn3,
  const double fnp3,
  const double Fp,
  const double* s2,
  const double* s3,
  const double* r12,
  double* f12)
{
  double fn_factor2 = Fp * fn2;
  double fnp_factor2 = Fp * fnp2 * d12inv;
  double fn_factor3 = Fp * fn3;
  double fnp_factor3 = Fp * fnp3 * d12inv;

  // s2[0]
  double tmp0 = C4B_233[0] * (s3[0] * s3[0]) + C4B_233[1] * (s3[2] * s3[2] + s3[1] * s3[1]) +
                C4B_233[4] * (-s3[5] * s3[5] - s3[6] * s3[6]);
  double tmp1 = tmp0 * (3.0 * r12[2] * r12[2] - d12 * d12) * fnp_factor2;
  double tmp2 = tmp0 * fn_factor2;
  f12[0] += tmp1 * r12[0] - tmp2 * 2.0 * r12[0];
  f12[1] += tmp1 * r12[1] - tmp2 * 2.0 * r12[1];
  f12[2] += tmp1 * r12[2] + tmp2 * 4.0 * r12[2];

  // s2[1]
  tmp0 = C4B_233[3] * (s3[0] * s3[1]) + C4B_233[8] * (s3[3] * s3[1] + s3[2] * s3[4]) +
         C4B_233[9] * (s3[4] * s3[6] + s3[5] * s3[3]);
  tmp1 = tmp0 * r12[0] * r12[2] * fnp_factor2;
  tmp2 = tmp0 * fn_factor2;
  f12[0] += tmp1 * r12[0] + tmp2 * r12[2];
  f12[1] += tmp1 * r12[1];
  f12[2] += tmp1 * r12[2] + tmp2 * r12[0];

  // s2[2]
  tmp0 = C4B_233[3] * (s3[2] * s3[0]) + C4B_233[8] * (s3[4] * s3[1] - s3[2] * s3[3]) +
         C4B_233[9] * (s3[3] * s3[6] - s3[5] * s3[4]);
  tmp1 = tmp0 * r12[1] * r12[2] * fnp_factor2;
  tmp2 = tmp0 * fn_factor2;
  f12[0] += tmp1 * r12[0];
  f12[1] += tmp1 * r12[1] + tmp2 * r12[2];
  f12[2] += tmp1 * r12[2] + tmp2 * r12[1];

  // s2[3]
  tmp0 = C4B_233[2] * (-s3[2] * s3[2] + s3[1] * s3[1]) +
         C4B_233[5] * (-s3[5] * s3[1] - s3[2] * s3[6]) + C4B_233[7] * (-s3[3] * s3[0]);
  tmp1 = tmp0 * (r12[0] * r12[0] - r12[1] * r12[1]) * fnp_factor2;
  tmp2 = tmp0 * fn_factor2;
  f12[0] += tmp1 * r12[0] + tmp2 * 2.0 * r12[0];
  f12[1] += tmp1 * r12[1] - tmp2 * 2.0 * r12[1];
  f12[2] += tmp1 * r12[2];

  // s2[4]
  tmp0 = C4B_233[5] * (-s3[6] * s3[1] + s3[2] * s3[5]) + C4B_233[6] * (s3[2] * s3[1]) +
         C4B_233[7] * (-s3[4] * s3[0]);
  tmp1 = tmp0 * (2.0 * r12[0] * r12[1]) * fnp_factor2;
  tmp2 = tmp0 * fn_factor2;
  f12[0] += tmp1 * r12[0] + tmp2 * 2.0 * r12[1];
  f12[1] += tmp1 * r12[1] + tmp2 * 2.0 * r12[0];
  f12[2] += tmp1 * r12[2];

  // s3[0]
  tmp0 = 2.0 * C4B_233[0] * s2[0] * s3[0] + C4B_233[3] * (s2[1] * s3[1] + s2[2] * s3[2]) +
         C4B_233[7] * (-s2[3] * s3[3] - s2[4] * s3[4]);
  tmp1 = tmp0 * (5.0 * r12[2] * r12[2] - 3.0 * d12 * d12) * r12[2] * fnp_factor3;
  tmp2 = tmp0 * fn_factor3;
  f12[0] += tmp1 * r12[0] - tmp2 * 6.0 * r12[2] * r12[0];
  f12[1] += tmp1 * r12[1] - tmp2 * 6.0 * r12[2] * r12[1];
  f12[2] += tmp1 * r12[2] + tmp2 * (9.0 * r12[2] * r12[2] - 3.0 * d12 * d12);

  // s3[1]
  tmp0 = 2.0 * C4B_233[1] * s2[0] * s3[1] + 2.0 * C4B_233[2] * s2[3] * s3[1] +
         C4B_233[3] * (s2[1] * s3[0]) + C4B_233[5] * (-s2[4] * s3[6] - s2[3] * s3[5]) +
         C4B_233[6] * (s2[4] * s3[2]) + C4B_233[8] * (s2[1] * s3[3] + s2[2] * s3[4]);
  tmp1 = tmp0 * (5.0 * r12[2] * r12[2] - d12 * d12) * r12[0] * fnp_factor3;
  tmp2 = tmp0 * fn_factor3;
  f12[0] +=
    tmp1 * r12[0] + tmp2 * (4.0 * r12[2] * r12[2] - 3.0 * r12[0] * r12[0] - r12[1] * r12[1]);
  f12[1] += tmp1 * r12[1] - tmp2 * (2.0 * r12[0] * r12[1]);
  f12[2] += tmp1 * r12[2] + tmp2 * (8.0 * r12[0] * r12[2]);

  // s3[2]
  tmp0 = 2.0 * C4B_233[1] * s2[0] * s3[2] - 2.0 * C4B_233[2] * s2[3] * s3[2] +
         C4B_233[3] * (s2[2] * s3[0]) + C4B_233[5] * (-s2[3] * s3[6] + s2[4] * s3[5]) +
         C4B_233[6] * (s2[4] * s3[1]) + C4B_233[8] * (s2[1] * s3[4] - s2[2] * s3[3]);
  tmp1 = tmp0 * (5.0 * r12[2] * r12[2] - d12 * d12) * r12[1] * fnp_factor3;
  tmp2 = tmp0 * fn_factor3;
  f12[0] += tmp1 * r12[0] - tmp2 * (2.0 * r12[0] * r12[1]);
  f12[1] +=
    tmp1 * r12[1] + tmp2 * (4.0 * r12[2] * r12[2] - r12[0] * r12[0] - 3.0 * r12[1] * r12[1]);
  f12[2] += tmp1 * r12[2] + tmp2 * (8.0 * r12[1] * r12[2]);

  // s3[3]
  tmp0 = C4B_233[7] * (-s2[3] * s3[0]) + C4B_233[8] * (s2[1] * s3[1] - s2[2] * s3[2]) +
         C4B_233[9] * (s2[2] * s3[6] + s2[1] * s3[5]);
  tmp1 = tmp0 * (r12[0] * r12[0] - r12[1] * r12[1]) * r12[2] * fnp_factor3;
  tmp2 = tmp0 * fn_factor3;
  f12[0] += tmp1 * r12[0] + tmp2 * (2.0 * r12[0] * r12[2]);
  f12[1] += tmp1 * r12[1] - tmp2 * (2.0 * r12[1] * r12[2]);
  f12[2] += tmp1 * r12[2] + tmp2 * (r12[0] * r12[0] - r12[1] * r12[1]);

  // s3[4]
  tmp0 = C4B_233[7] * (-s2[4] * s3[0]) + C4B_233[8] * (s2[2] * s3[1] + s2[1] * s3[2]) +
         C4B_233[9] * (s2[1] * s3[6] - s2[2] * s3[5]);
  tmp1 = tmp0 * (2.0 * r12[0] * r12[1] * r12[2]) * fnp_factor3;
  tmp2 = tmp0 * fn_factor3;
  f12[0] += tmp1 * r12[0] + tmp2 * (2.0 * r12[1] * r12[2]);
  f12[1] += tmp1 * r12[1] + tmp2 * (2.0 * r12[0] * r12[2]);
  f12[2] += tmp1 * r12[2] + tmp2 * (2.0 * r12[0] * r12[1]);

  // s3[5]
  tmp0 = -2.0 * C4B_233[4] * s2[0] * s3[5] + C4B_233[5] * (s2[4] * s3[2] - s2[3] * s3[1]) +
         C4B_233[9] * (s2[1] * s3[3] - s2[2] * s3[4]);
  tmp1 = tmp0 * (r12[0] * r12[0] - 3.0 * r12[1] * r12[1]) * r12[0] * fnp_factor3;
  tmp2 = tmp0 * fn_factor3;
  f12[0] += tmp1 * r12[0] + tmp2 * (3.0 * (r12[0] * r12[0] - r12[1] * r12[1]));
  f12[1] += tmp1 * r12[1] - tmp2 * (6.0 * r12[0] * r12[1]);
  f12[2] += tmp1 * r12[2];

  // s3[6]
  tmp0 = -2.0 * C4B_233[4] * s2[0] * s3[6] + C4B_233[5] * (-s2[3] * s3[2] - s2[4] * s3[1]) +
         C4B_233[9] * (s2[1] * s3[4] + s2[2] * s3[3]);
  tmp1 = tmp0 * (3.0 * r12[0] * r12[0] - r12[1] * r12[1]) * r12[1] * fnp_factor3;
  tmp2 = tmp0 * fn_factor3;
  f12[0] += tmp1 * r12[0] + tmp2 * (6.0 * r12[0] * r12[1]);
  f12[1] += tmp1 * r12[1] + tmp2 * (3.0 * (r12[0] * r12[0] - r12[1] * r12[1]));
  f12[2] += tmp1 * r12[2];
}

void get_f12_4body_134(
  const double d12,
  const double d12inv,
  const double fn1,
  const double fnp1,
  const double fn3,
  const double fnp3,
  const double fn4,
  const double fnp4,
  const double Fp,
  const double* s1,
  const double* s3,
  const double* s4,
  const double* r12,
  double* f12)
{
  // s1
  double fn_factor = Fp * fn1;
  double fnp_factor = Fp * fnp1 * d12inv;

  double tmp0 = C4B_134[1] * s4[0] * s3[0] +
                C4B_134[5] * (s3[2] * s4[2] + s4[1] * s3[1]) +
                C4B_134[7] * (s3[3] * s4[3] + s3[4] * s4[4]) +
                C4B_134[8] * (s3[5] * s4[5] + s3[6] * s4[6]);
  double tmp1 = tmp0 * r12[2] * fnp_factor;
  double tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0];
  f12[1] += tmp1 * r12[1];
  f12[2] += tmp1 * r12[2] + tmp2;

  tmp0 = -C4B_134[0] * s4[0] * s3[1] +
         C4B_134[2] * (-s3[5] * s4[3] - s3[6] * s4[4]) +
         C4B_134[3] * (s3[2] * s4[4] + s4[3] * s3[1]) +
         C4B_134[4] * s4[1] * s3[0] +
         C4B_134[5] * (-s3[3] * s4[1] - s3[4] * s4[2]) +
         C4B_134[6] * (s3[5] * s4[7] + s3[6] * s4[8]) +
         C4B_134[9] * (s3[3] * s4[5] + s3[4] * s4[6]);
  tmp1 = tmp0 * r12[0] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2;
  f12[1] += tmp1 * r12[1];
  f12[2] += tmp1 * r12[2];

  tmp0 = -C4B_134[0] * s3[2] * s4[0] +
         C4B_134[2] * (-s3[6] * s4[3] + s3[5] * s4[4]) +
         C4B_134[3] * (-s3[2] * s4[3] + s4[4] * s3[1]) +
         C4B_134[4] * s4[2] * s3[0] +
         C4B_134[5] * (-s3[4] * s4[1] + s3[3] * s4[2]) +
         C4B_134[6] * (-s3[6] * s4[7] + s3[5] * s4[8]) +
         C4B_134[9] * (-s3[4] * s4[5] + s3[3] * s4[6]);
  tmp1 = tmp0 * r12[1] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0];
  f12[1] += tmp1 * r12[1] + tmp2;
  f12[2] += tmp1 * r12[2];

  // s3
  fn_factor = Fp * fn3;
  fnp_factor = Fp * fnp3 * d12inv;

  tmp0 = C4B_134[1] * s1[0] * s4[0] +
         C4B_134[4] * (s1[1] * s4[1] + s1[2] * s4[2]);
  tmp1 = tmp0 * (5.0 * r12[2] * r12[2] - 3.0 * d12 * d12) * r12[2] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] - tmp2 * 6.0 * r12[2] * r12[0];
  f12[1] += tmp1 * r12[1] - tmp2 * 6.0 * r12[2] * r12[1];
  f12[2] += tmp1 * r12[2] + tmp2 * (9.0 * r12[2] * r12[2] - 3.0 * d12 * d12);

  tmp0 = -C4B_134[0] * s1[1] * s4[0] +
         C4B_134[3] * (s1[1] * s4[3] + s1[2] * s4[4]) +
         C4B_134[5] * s1[0] * s4[1];
  tmp1 = tmp0 * (5.0 * r12[2] * r12[2] - d12 * d12) * r12[0] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * (4.0 * r12[2] * r12[2] - 3.0 * r12[0] * r12[0] - r12[1] * r12[1]);
  f12[1] += tmp1 * r12[1] - tmp2 * (2.0 * r12[0] * r12[1]);
  f12[2] += tmp1 * r12[2] + tmp2 * (8.0 * r12[0] * r12[2]);

  tmp0 = -C4B_134[0] * s4[0] * s1[2] +
         C4B_134[3] * (-s4[3] * s1[2] + s1[1] * s4[4]) +
         C4B_134[5] * s1[0] * s4[2];
  tmp1 = tmp0 * (5.0 * r12[2] * r12[2] - d12 * d12) * r12[1] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] - tmp2 * (2.0 * r12[0] * r12[1]);
  f12[1] += tmp1 * r12[1] + tmp2 * (4.0 * r12[2] * r12[2] - r12[0] * r12[0] - 3.0 * r12[1] * r12[1]);
  f12[2] += tmp1 * r12[2] + tmp2 * (8.0 * r12[1] * r12[2]);

  tmp0 = C4B_134[5] * (-s1[1] * s4[1] + s1[2] * s4[2]) +
         C4B_134[7] * s1[0] * s4[3] +
         C4B_134[9] * (s1[1] * s4[5] + s1[2] * s4[6]);
  tmp1 = tmp0 * (r12[0] * r12[0] - r12[1] * r12[1]) * r12[2] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * (2.0 * r12[0] * r12[2]);
  f12[1] += tmp1 * r12[1] - tmp2 * (2.0 * r12[1] * r12[2]);
  f12[2] += tmp1 * r12[2] + tmp2 * (r12[0] * r12[0] - r12[1] * r12[1]);

  tmp0 = C4B_134[5] * (-s1[1] * s4[2] - s1[2] * s4[1]) +
         C4B_134[7] * s1[0] * s4[4] +
         C4B_134[9] * (s1[1] * s4[6] - s1[2] * s4[5]);
  tmp1 = tmp0 * (2.0 * r12[0] * r12[1] * r12[2]) * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * (2.0 * r12[1] * r12[2]);
  f12[1] += tmp1 * r12[1] + tmp2 * (2.0 * r12[0] * r12[2]);
  f12[2] += tmp1 * r12[2] + tmp2 * (2.0 * r12[0] * r12[1]);

  tmp0 = C4B_134[2] * (-s1[1] * s4[3] + s1[2] * s4[4]) +
         C4B_134[6] * (s1[1] * s4[7] + s1[2] * s4[8]) +
         C4B_134[8] * s1[0] * s4[5];
  tmp1 = tmp0 * (r12[0] * r12[0] - 3.0 * r12[1] * r12[1]) * r12[0] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * (3.0 * (r12[0] * r12[0] - r12[1] * r12[1]));
  f12[1] += tmp1 * r12[1] - tmp2 * (6.0 * r12[0] * r12[1]);
  f12[2] += tmp1 * r12[2];

  tmp0 = C4B_134[2] * (-s1[1] * s4[4] - s1[2] * s4[3]) +
         C4B_134[6] * (s1[1] * s4[8] - s1[2] * s4[7]) +
         C4B_134[8] * s1[0] * s4[6];
  tmp1 = tmp0 * (3.0 * r12[0] * r12[0] - r12[1] * r12[1]) * r12[1] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * (6.0 * r12[0] * r12[1]);
  f12[1] += tmp1 * r12[1] + tmp2 * (3.0 * (r12[0] * r12[0] - r12[1] * r12[1]));
  f12[2] += tmp1 * r12[2];

  // s4
  fn_factor = Fp * fn4;
  fnp_factor = Fp * fnp4 * d12inv;

  tmp0 = C4B_134[0] * (-s3[2] * s1[2] - s1[1] * s3[1]) +
         C4B_134[1] * s1[0] * s3[0];
  tmp1 = tmp0 * (35.0 * r12[2]*r12[2]*r12[2]*r12[2] - 30.0 * d12*d12 * r12[2]*r12[2] +
                 3.0 * d12*d12*d12*d12) * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * 12.0 * r12[0] * (r12[0]*r12[0] + r12[1]*r12[1] - 4.0*r12[2]*r12[2]);
  f12[1] += tmp1 * r12[1] + tmp2 * 12.0 * r12[1] * (r12[0]*r12[0] + r12[1]*r12[1] - 4.0*r12[2]*r12[2]);
  f12[2] += tmp1 * r12[2] + tmp2 * 16.0 * r12[2] * (-3.0*r12[0]*r12[0] - 3.0*r12[1]*r12[1] + 2.0*r12[2]*r12[2]);

  tmp0 = C4B_134[4] * s1[1] * s3[0] +
         C4B_134[5] * (s1[0] * s3[1] - s1[1] * s3[3] - s1[2] * s3[4]);
  tmp1 = tmp0 * (7.0 * r12[2]*r12[2] - 3.0 * d12*d12) * r12[0] * r12[2] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * r12[2] * (-9.0*r12[0]*r12[0] - 3.0*r12[1]*r12[1] + 4.0*r12[2]*r12[2]);
  f12[1] += tmp1 * r12[1] - tmp2 * 6.0 * r12[0] * r12[1] * r12[2];
  f12[2] += tmp1 * r12[2] - tmp2 * 3.0 * r12[0] * (r12[0]*r12[0] + r12[1]*r12[1] - 4.0*r12[2]*r12[2]);

  tmp0 = C4B_134[4] * s1[2] * s3[0] +
         C4B_134[5] * (s1[0] * s3[2] - s1[1] * s3[4] + s1[2] * s3[3]);
  tmp1 = tmp0 * (7.0 * r12[2]*r12[2] - 3.0 * d12*d12) * r12[1] * r12[2] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] - tmp2 * 6.0 * r12[0] * r12[1] * r12[2];
  f12[1] += tmp1 * r12[1] + tmp2 * r12[2] * (-3.0*r12[0]*r12[0] - 9.0*r12[1]*r12[1] + 4.0*r12[2]*r12[2]);
  f12[2] += tmp1 * r12[2] - tmp2 * 3.0 * r12[1] * (r12[0]*r12[0] + r12[1]*r12[1] - 4.0*r12[2]*r12[2]);

  tmp0 = C4B_134[2] * (-s1[1] * s3[5] - s1[2] * s3[6]) +
         C4B_134[3] * (-s3[2] * s1[2] + s1[1] * s3[1]) +
         C4B_134[7] * s1[0] * s3[3];
  tmp1 = tmp0 * (7.0 * r12[2]*r12[2] - d12*d12) * (r12[0]*r12[0] - r12[1]*r12[1]) * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] - tmp2 * 4.0 * r12[0] * (r12[0]*r12[0] - 3.0*r12[2]*r12[2]);
  f12[1] += tmp1 * r12[1] + tmp2 * 4.0 * r12[1] * (r12[1]*r12[1] - 3.0*r12[2]*r12[2]);
  f12[2] += tmp1 * r12[2] + tmp2 * 12.0 * r12[2] * (r12[0]*r12[0] - r12[1]*r12[1]);

  tmp0 = C4B_134[2] * (-s1[1] * s3[6] + s1[2] * s3[5]) +
         C4B_134[3] * (s1[1] * s3[2] + s1[2] * s3[1]) +
         C4B_134[7] * s1[0] * s3[4];
  tmp1 = tmp0 * (7.0 * r12[2]*r12[2] - d12*d12) * 2.0 * r12[0] * r12[1] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] - tmp2 * 2.0 * r12[1] * (3.0*r12[0]*r12[0] + r12[1]*r12[1] - 6.0*r12[2]*r12[2]);
  f12[1] += tmp1 * r12[1] - tmp2 * 2.0 * r12[0] * (r12[0]*r12[0] + 3.0*r12[1]*r12[1] - 6.0*r12[2]*r12[2]);
  f12[2] += tmp1 * r12[2] + tmp2 * 24.0 * r12[0] * r12[1] * r12[2];

  tmp0 = C4B_134[8] * s1[0] * s3[5] +
         C4B_134[9] * (s1[1] * s3[3] - s1[2] * s3[4]);
  tmp1 = tmp0 * (r12[0]*r12[0] - 3.0*r12[1]*r12[1]) * r12[0] * r12[2] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * 3.0 * r12[2] * (r12[0]*r12[0] - r12[1]*r12[1]);
  f12[1] += tmp1 * r12[1] - tmp2 * 6.0 * r12[0] * r12[1] * r12[2];
  f12[2] += tmp1 * r12[2] + tmp2 * r12[0] * (r12[0]*r12[0] - 3.0*r12[1]*r12[1]);

  tmp0 = C4B_134[8] * s1[0] * s3[6] +
         C4B_134[9] * (s1[1] * s3[4] + s1[2] * s3[3]);
  tmp1 = tmp0 * (3.0*r12[0]*r12[0] - r12[1]*r12[1]) * r12[1] * r12[2] * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * 6.0 * r12[0] * r12[1] * r12[2];
  f12[1] += tmp1 * r12[1] + tmp2 * 3.0 * r12[2] * (r12[0]*r12[0] - r12[1]*r12[1]);
  f12[2] += tmp1 * r12[2] + tmp2 * r12[1] * (3.0*r12[0]*r12[0] - r12[1]*r12[1]);

  tmp0 = C4B_134[6] * (s1[1] * s3[5] - s1[2] * s3[6]);
  tmp1 = tmp0 * (r12[0]*r12[0]*r12[0]*r12[0] - 6.0*r12[0]*r12[0]*r12[1]*r12[1] +
                 r12[1]*r12[1]*r12[1]*r12[1]) * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * 4.0 * r12[0] * (r12[0]*r12[0] - 3.0*r12[1]*r12[1]);
  f12[1] += tmp1 * r12[1] + tmp2 * 4.0 * r12[1] * (-3.0*r12[0]*r12[0] + r12[1]*r12[1]);
  f12[2] += tmp1 * r12[2];

  tmp0 = C4B_134[6] * (s1[1] * s3[6] + s1[2] * s3[5]);
  tmp1 = tmp0 * 4.0 * r12[0] * r12[1] * (r12[0]*r12[0] - r12[1]*r12[1]) * fnp_factor;
  tmp2 = tmp0 * fn_factor;
  f12[0] += tmp1 * r12[0] + tmp2 * 4.0 * r12[1] * (3.0*r12[0]*r12[0] - r12[1]*r12[1]);
  f12[1] += tmp1 * r12[1] + tmp2 * 4.0 * r12[0] * (r12[0]*r12[0] - 3.0*r12[1]*r12[1]);
  f12[2] += tmp1 * r12[2];
}

void get_f12_1(
  const double d12inv,
  const double fn,
  const double fnp,
  const double Fp,
  const double* s,
  const double* r12,
  double* f12)
{
  double tmp = s[1] * r12[0];
  tmp += s[2] * r12[1];
  tmp *= 2.0;
  tmp += s[0] * r12[2];
  tmp *= Fp * fnp * d12inv * 2.0;
  for (int d = 0; d < 3; ++d) {
    f12[d] += tmp * r12[d];
  }
  tmp = Fp * fn * 2.0;
  f12[0] += tmp * 2.0 * s[1];
  f12[1] += tmp * 2.0 * s[2];
  f12[2] += tmp * s[0];
}

void get_f12_2(
  const double d12,
  const double d12inv,
  const double fn,
  const double fnp,
  const double Fp,
  const double* s,
  const double* r12,
  double* f12)
{
  double tmp = s[1] * r12[0] * r12[2];               // Re[Y21]
  tmp += s[2] * r12[1] * r12[2];                     // Im[Y21]
  tmp += s[3] * (r12[0] * r12[0] - r12[1] * r12[1]); // Re[Y22]
  tmp += s[4] * 2.0 * r12[0] * r12[1];               // Im[Y22]
  tmp *= 2.0;
  tmp += s[0] * (3.0 * r12[2] * r12[2] - d12 * d12); // Y20
  tmp *= Fp * fnp * d12inv * 2.0;
  for (int d = 0; d < 3; ++d) {
    f12[d] += tmp * r12[d];
  }
  tmp = Fp * fn * 4.0;
  f12[0] += tmp * (-s[0] * r12[0] + s[1] * r12[2] + 2.0 * s[3] * r12[0] + 2.0 * s[4] * r12[1]);
  f12[1] += tmp * (-s[0] * r12[1] + s[2] * r12[2] - 2.0 * s[3] * r12[1] + 2.0 * s[4] * r12[0]);
  f12[2] += tmp * (2.0 * s[0] * r12[2] + s[1] * r12[0] + s[2] * r12[1]);
}

void get_f12_3(
  const double d12,
  const double d12inv,
  const double fn,
  const double fnp,
  const double Fp,
  const double* s,
  const double* r12,
  double* f12)
{
  double d12sq = d12 * d12;
  double x2 = r12[0] * r12[0];
  double y2 = r12[1] * r12[1];
  double z2 = r12[2] * r12[2];
  double xy = r12[0] * r12[1];
  double xz = r12[0] * r12[2];
  double yz = r12[1] * r12[2];

  double tmp = s[1] * (5.0 * z2 - d12sq) * r12[0];
  tmp += s[2] * (5.0 * z2 - d12sq) * r12[1];
  tmp += s[3] * (x2 - y2) * r12[2];
  tmp += s[4] * 2.0 * xy * r12[2];
  tmp += s[5] * r12[0] * (x2 - 3.0 * y2);
  tmp += s[6] * r12[1] * (3.0 * x2 - y2);
  tmp *= 2.0;
  tmp += s[0] * (5.0 * z2 - 3.0 * d12sq) * r12[2];
  tmp *= Fp * fnp * d12inv * 2.0;
  for (int d = 0; d < 3; ++d) {
    f12[d] += tmp * r12[d];
  }

  // x
  tmp = s[1] * (4.0 * z2 - 3.0 * x2 - y2);
  tmp += s[2] * (-2.0 * xy);
  tmp += s[3] * 2.0 * xz;
  tmp += s[4] * (2.0 * yz);
  tmp += s[5] * (3.0 * (x2 - y2));
  tmp += s[6] * (6.0 * xy);
  tmp *= 2.0;
  tmp += s[0] * (-6.0 * xz);
  f12[0] += tmp * Fp * fn * 2.0;
  // y
  tmp = s[1] * (-2.0 * xy);
  tmp += s[2] * (4.0 * z2 - 3.0 * y2 - x2);
  tmp += s[3] * (-2.0 * yz);
  tmp += s[4] * (2.0 * xz);
  tmp += s[5] * (-6.0 * xy);
  tmp += s[6] * (3.0 * (x2 - y2));
  tmp *= 2.0;
  tmp += s[0] * (-6.0 * yz);
  f12[1] += tmp * Fp * fn * 2.0;
  // z
  tmp = s[1] * (8.0 * xz);
  tmp += s[2] * (8.0 * yz);
  tmp += s[3] * (x2 - y2);
  tmp += s[4] * (2.0 * xy);
  tmp *= 2.0;
  tmp += s[0] * (9.0 * z2 - 3.0 * d12sq);
  f12[2] += tmp * Fp * fn * 2.0;
}

void get_f12_4(
  const double x,
  const double y,
  const double z,
  const double r,
  const double rinv,
  const double fn,
  const double fnp,
  const double Fp,
  const double* s,
  double* f12)
{
  const double r2 = r * r;
  const double x2 = x * x;
  const double y2 = y * y;
  const double z2 = z * z;
  const double xy = x * y;
  const double xz = x * z;
  const double yz = y * z;
  const double xyz = x * yz;
  const double x2my2 = x2 - y2;

  double tmp = s[1] * (7.0 * z2 - 3.0 * r2) * xz; // Y41_real
  tmp += s[2] * (7.0 * z2 - 3.0 * r2) * yz;       // Y41_imag
  tmp += s[3] * (7.0 * z2 - r2) * x2my2;          // Y42_real
  tmp += s[4] * (7.0 * z2 - r2) * 2.0 * xy;       // Y42_imag
  tmp += s[5] * (x2 - 3.0 * y2) * xz;             // Y43_real
  tmp += s[6] * (3.0 * x2 - y2) * yz;             // Y43_imag
  tmp += s[7] * (x2my2 * x2my2 - 4.0 * x2 * y2);  // Y44_real
  tmp += s[8] * (4.0 * xy * x2my2);               // Y44_imag
  tmp *= 2.0;
  tmp += s[0] * ((35.0 * z2 - 30.0 * r2) * z2 + 3.0 * r2 * r2); // Y40
  tmp *= Fp * fnp * rinv * 2.0;
  f12[0] += tmp * x;
  f12[1] += tmp * y;
  f12[2] += tmp * z;

  // x
  tmp = s[1] * z * (7.0 * z2 - 3.0 * r2 - 6.0 * x2);  // Y41_real
  tmp += s[2] * (-6.0 * xyz);                         // Y41_imag
  tmp += s[3] * 4.0 * x * (3.0 * z2 - x2);            // Y42_real
  tmp += s[4] * 2.0 * y * (7.0 * z2 - r2 - 2.0 * x2); // Y42_imag
  tmp += s[5] * 3.0 * z * x2my2;                      // Y43_real
  tmp += s[6] * 6.0 * xyz;                            // Y43_imag
  tmp += s[7] * 4.0 * x * (x2 - 3.0 * y2);            // Y44_real
  tmp += s[8] * 4.0 * y * (3.0 * x2 - y2);            // Y44_imag
  tmp *= 2.0;
  tmp += s[0] * 12.0 * x * (r2 - 5.0 * z2); // Y40
  f12[0] += tmp * Fp * fn * 2.0;
  // y
  tmp = s[1] * (-6.0 * xyz);                          // Y41_real
  tmp += s[2] * z * (7.0 * z2 - 3.0 * r2 - 6.0 * y2); // Y41_imag
  tmp += s[3] * 4.0 * y * (y2 - 3.0 * z2);            // Y42_real
  tmp += s[4] * 2.0 * x * (7.0 * z2 - r2 - 2.0 * y2); // Y42_imag
  tmp += s[5] * (-6.0 * xyz);                         // Y43_real
  tmp += s[6] * 3.0 * z * x2my2;                      // Y43_imag
  tmp += s[7] * 4.0 * y * (y2 - 3.0 * x2);            // Y44_real
  tmp += s[8] * 4.0 * x * (x2 - 3.0 * y2);            // Y44_imag
  tmp *= 2.0;
  tmp += s[0] * 12.0 * y * (r2 - 5.0 * z2); // Y40
  f12[1] += tmp * Fp * fn * 2.0;
  // z
  tmp = s[1] * 3.0 * x * (5.0 * z2 - r2);  // Y41_real
  tmp += s[2] * 3.0 * y * (5.0 * z2 - r2); // Y41_imag
  tmp += s[3] * 12.0 * z * x2my2;          // Y42_real
  tmp += s[4] * 24.0 * xyz;                // Y42_imag
  tmp += s[5] * x * (x2 - 3.0 * y2);       // Y43_real
  tmp += s[6] * y * (3.0 * x2 - y2);       // Y43_imag
  tmp *= 2.0;
  tmp += s[0] * 16.0 * z * (5.0 * z2 - 3.0 * r2); // Y40
  f12[2] += tmp * Fp * fn * 2.0;
}

template <int L>
void calculate_s_one(
  const int n, const int n_max_angular_plus_1, const double* Fp, const double* sum_fxyz, double* s)
{
  const int L_minus_1 = L - 1;
  const int L_twice_plus_1 = 2 * L + 1;
  const int L_square_minus_1 = L * L - 1;
  double Fp_factor = 2.0 * Fp[L_minus_1 * n_max_angular_plus_1 + n];
  s[0] = sum_fxyz[n * NUM_OF_ABC + L_square_minus_1] * C3B[L_square_minus_1] * Fp_factor;
  Fp_factor *= 2.0;
  for (int k = 1; k < L_twice_plus_1; ++k) {
    s[k] = sum_fxyz[n * NUM_OF_ABC + L_square_minus_1 + k] * C3B[L_square_minus_1 + k] * Fp_factor;
  }
}

template <int L>
void accumulate_f12_one(
  const double d12inv,
  const double fn,
  const double fnp,
  const double* s,
  const double* r12,
  double* f12)
{
  const double dx[3] = {
    (1.0 - r12[0] * r12[0]) * d12inv, -r12[0] * r12[1] * d12inv, -r12[0] * r12[2] * d12inv};
  const double dy[3] = {
    -r12[0] * r12[1] * d12inv, (1.0 - r12[1] * r12[1]) * d12inv, -r12[1] * r12[2] * d12inv};
  const double dz[3] = {
    -r12[0] * r12[2] * d12inv, -r12[1] * r12[2] * d12inv, (1.0 - r12[2] * r12[2]) * d12inv};

  double z_pow[L + 1] = {1.0};
  for (int n = 1; n <= L; ++n) {
    z_pow[n] = r12[2] * z_pow[n - 1];
  }

  double real_part = 1.0;
  double imag_part = 0.0;
  for (int n1 = 0; n1 <= L; ++n1) {
    int n2_start = (L + n1) % 2 == 0 ? 0 : 1;
    double z_factor = 0.0;
    double dz_factor = 0.0;
    for (int n2 = n2_start; n2 <= L - n1; n2 += 2) {
      if (L == 1) {
        z_factor += Z_COEFFICIENT_1[n1][n2] * z_pow[n2];
        if (n2 > 0) {
          dz_factor += Z_COEFFICIENT_1[n1][n2] * n2 * z_pow[n2 - 1];
        }
      }
      if (L == 2) {
        z_factor += Z_COEFFICIENT_2[n1][n2] * z_pow[n2];
        if (n2 > 0) {
          dz_factor += Z_COEFFICIENT_2[n1][n2] * n2 * z_pow[n2 - 1];
        }
      }
      if (L == 3) {
        z_factor += Z_COEFFICIENT_3[n1][n2] * z_pow[n2];
        if (n2 > 0) {
          dz_factor += Z_COEFFICIENT_3[n1][n2] * n2 * z_pow[n2 - 1];
        }
      }
      if (L == 4) {
        z_factor += Z_COEFFICIENT_4[n1][n2] * z_pow[n2];
        if (n2 > 0) {
          dz_factor += Z_COEFFICIENT_4[n1][n2] * n2 * z_pow[n2 - 1];
        }
      }
      if (L == 5) {
        z_factor += Z_COEFFICIENT_5[n1][n2] * z_pow[n2];
        if (n2 > 0) {
          dz_factor += Z_COEFFICIENT_5[n1][n2] * n2 * z_pow[n2 - 1];
        }
      }
      if (L == 6) {
        z_factor += Z_COEFFICIENT_6[n1][n2] * z_pow[n2];
        if (n2 > 0) {
          dz_factor += Z_COEFFICIENT_6[n1][n2] * n2 * z_pow[n2 - 1];
        }
      }
      if (L == 7) {
        z_factor += Z_COEFFICIENT_7[n1][n2] * z_pow[n2];
        if (n2 > 0) {
          dz_factor += Z_COEFFICIENT_7[n1][n2] * n2 * z_pow[n2 - 1];
        }
      }
      if (L == 8) {
        z_factor += Z_COEFFICIENT_8[n1][n2] * z_pow[n2];
        if (n2 > 0) {
          dz_factor += Z_COEFFICIENT_8[n1][n2] * n2 * z_pow[n2 - 1];
        }
      }
    }
    if (n1 == 0) {
      for (int d = 0; d < 3; ++d) {
        f12[d] += s[0] * (z_factor * fnp * r12[d] + fn * dz_factor * dz[d]);
      }
    } else {
      double real_part_n1 = n1 * real_part;
      double imag_part_n1 = n1 * imag_part;
      for (int d = 0; d < 3; ++d) {
        double real_part_dx = dx[d];
        double imag_part_dy = dy[d];
        complex_product(real_part_n1, imag_part_n1, real_part_dx, imag_part_dy);
        f12[d] += (s[2 * n1 - 1] * real_part_dx + s[2 * n1 - 0] * imag_part_dy) * z_factor * fn;
      }
      complex_product(r12[0], r12[1], real_part, imag_part);
      const double xy_temp = s[2 * n1 - 1] * real_part + s[2 * n1 - 0] * imag_part;
      for (int d = 0; d < 3; ++d) {
        f12[d] += xy_temp * (z_factor * fnp * r12[d] + fn * dz_factor * dz[d]);
      }
    }
  }
}

void accumulate_f12(
  const int L_max,
  const int has_q_222,
  const int has_q_1111,
  const int has_q_112,
  const int has_q_123,
  const int has_q_233,
  const int has_q_134,
  const int num_L,
  const int n,
  const int n_max_angular_plus_1,
  const double d12,
  const double* r12,
  double fn,
  double fnp,
  const double* Fp,
  const double* sum_fxyz,
  double* f12)
{
  const double fn_original = fn;
  const double fnp_original = fnp;
  const double d12inv = 1.0 / d12;
  const double r12unit[3] = {r12[0] * d12inv, r12[1] * d12inv, r12[2] * d12inv};

  double fn_low = fn;
  double fnp_low = fnp;

  if (L_max >= 1) {
    fnp_low = fnp_low * d12inv - fn_low * d12inv * d12inv;
    fn_low = fn_low * d12inv;
    double s1[3] = {
      sum_fxyz[n * NUM_OF_ABC + 0] * C3B[0], sum_fxyz[n * NUM_OF_ABC + 1] * C3B[1],
      sum_fxyz[n * NUM_OF_ABC + 2] * C3B[2]};
    get_f12_1(d12inv, fn_low, fnp_low, Fp[n], s1, r12, f12);
  }

  if (L_max >= 2) {
    fnp_low = fnp_low * d12inv - fn_low * d12inv * d12inv;
    fn_low = fn_low * d12inv;
    double s2[5] = {
      sum_fxyz[n * NUM_OF_ABC + 3] * C3B[3], sum_fxyz[n * NUM_OF_ABC + 4] * C3B[4],
      sum_fxyz[n * NUM_OF_ABC + 5] * C3B[5], sum_fxyz[n * NUM_OF_ABC + 6] * C3B[6],
      sum_fxyz[n * NUM_OF_ABC + 7] * C3B[7]};
    get_f12_2(d12, d12inv, fn_low, fnp_low, Fp[n_max_angular_plus_1 + n], s2, r12, f12);
  }

  if (L_max >= 3) {
    fnp_low = fnp_low * d12inv - fn_low * d12inv * d12inv;
    fn_low = fn_low * d12inv;
    double s3[7] = {
      sum_fxyz[n * NUM_OF_ABC + 8] * C3B[8],   sum_fxyz[n * NUM_OF_ABC + 9] * C3B[9],
      sum_fxyz[n * NUM_OF_ABC + 10] * C3B[10], sum_fxyz[n * NUM_OF_ABC + 11] * C3B[11],
      sum_fxyz[n * NUM_OF_ABC + 12] * C3B[12], sum_fxyz[n * NUM_OF_ABC + 13] * C3B[13],
      sum_fxyz[n * NUM_OF_ABC + 14] * C3B[14]};
    get_f12_3(d12, d12inv, fn_low, fnp_low, Fp[2 * n_max_angular_plus_1 + n], s3, r12, f12);
  }

  if (L_max >= 4) {
    fnp_low = fnp_low * d12inv - fn_low * d12inv * d12inv;
    fn_low = fn_low * d12inv;
    double s4[9] = {
      sum_fxyz[n * NUM_OF_ABC + 15] * C3B[15], sum_fxyz[n * NUM_OF_ABC + 16] * C3B[16],
      sum_fxyz[n * NUM_OF_ABC + 17] * C3B[17], sum_fxyz[n * NUM_OF_ABC + 18] * C3B[18],
      sum_fxyz[n * NUM_OF_ABC + 19] * C3B[19], sum_fxyz[n * NUM_OF_ABC + 20] * C3B[20],
      sum_fxyz[n * NUM_OF_ABC + 21] * C3B[21], sum_fxyz[n * NUM_OF_ABC + 22] * C3B[22],
      sum_fxyz[n * NUM_OF_ABC + 23] * C3B[23]};
    get_f12_4(
      r12[0], r12[1], r12[2], d12, d12inv, fn_low, fnp_low, Fp[3 * n_max_angular_plus_1 + n], s4,
      f12);
  }
  if (L_max >= 5) {
    double s5[11];
    calculate_s_one<5>(n, n_max_angular_plus_1, Fp, sum_fxyz, s5);
    accumulate_f12_one<5>(d12inv, fn_original, fnp_original, s5, r12unit, f12);
  }
  if (L_max >= 6) {
    double s6[13];
    calculate_s_one<6>(n, n_max_angular_plus_1, Fp, sum_fxyz, s6);
    accumulate_f12_one<6>(d12inv, fn_original, fnp_original, s6, r12unit, f12);
  }
  if (L_max >= 7) {
    double s7[15];
    calculate_s_one<7>(n, n_max_angular_plus_1, Fp, sum_fxyz, s7);
    accumulate_f12_one<7>(d12inv, fn_original, fnp_original, s7, r12unit, f12);
  }
  if (L_max >= 8) {
    double s8[17];
    calculate_s_one<8>(n, n_max_angular_plus_1, Fp, sum_fxyz, s8);
    accumulate_f12_one<8>(d12inv, fn_original, fnp_original, s8, r12unit, f12);
  }

  if (num_L > L_max) {
    int L_index = L_max;
    double s1[3] = {
      sum_fxyz[n * NUM_OF_ABC + 0], sum_fxyz[n * NUM_OF_ABC + 1], sum_fxyz[n * NUM_OF_ABC + 2]};
    double s2[5] = {
      sum_fxyz[n * NUM_OF_ABC + 3], sum_fxyz[n * NUM_OF_ABC + 4], sum_fxyz[n * NUM_OF_ABC + 5],
      sum_fxyz[n * NUM_OF_ABC + 6], sum_fxyz[n * NUM_OF_ABC + 7]};

    fnp = fnp * d12inv - fn * d12inv * d12inv;
    fn = fn * d12inv;
    double fnp2 = fnp * d12inv - fn * d12inv * d12inv;
    double fn2 = fn * d12inv;

    if (has_q_222) {
      get_f12_4body(d12, d12inv, fn2, fnp2, Fp[(L_index++) * n_max_angular_plus_1 + n], s2, r12, f12);
    }
    if (has_q_1111) {
      get_f12_5body(d12, d12inv, fn, fnp, Fp[(L_index++) * n_max_angular_plus_1 + n], s1, r12, f12);
    }
    if (has_q_112) {
      get_f12_4body_2(
        d12, d12inv, fn, fnp, fn2, fnp2, Fp[(L_index++) * n_max_angular_plus_1 + n], s1, s2, r12, f12);
    }

    if (has_q_123 || has_q_233) {
      double fnp3 = fnp2 * d12inv - fn2 * d12inv * d12inv;
      double fn3 = fn2 * d12inv;
      double s3[7] = {
        sum_fxyz[n * NUM_OF_ABC + 8],  sum_fxyz[n * NUM_OF_ABC + 9],
        sum_fxyz[n * NUM_OF_ABC + 10], sum_fxyz[n * NUM_OF_ABC + 11],
        sum_fxyz[n * NUM_OF_ABC + 12], sum_fxyz[n * NUM_OF_ABC + 13],
        sum_fxyz[n * NUM_OF_ABC + 14]};
      if (has_q_123) {
        get_f12_4body_123(
          d12, d12inv, fn, fnp, fn2, fnp2, fn3, fnp3,
          Fp[(L_index++) * n_max_angular_plus_1 + n], s1, s2, s3, r12, f12);
      }
      if (has_q_233) {
        get_f12_4body_233(
          d12, d12inv, fn2, fnp2, fn3, fnp3,
          Fp[(L_index++) * n_max_angular_plus_1 + n], s2, s3, r12, f12);
      }
    }
    if (has_q_134) {
      double fnp3 = fnp2 * d12inv - fn2 * d12inv * d12inv;
      double fn3 = fn2 * d12inv;
      double s3[7] = {
        sum_fxyz[n * NUM_OF_ABC + 8],  sum_fxyz[n * NUM_OF_ABC + 9],
        sum_fxyz[n * NUM_OF_ABC + 10], sum_fxyz[n * NUM_OF_ABC + 11],
        sum_fxyz[n * NUM_OF_ABC + 12], sum_fxyz[n * NUM_OF_ABC + 13],
        sum_fxyz[n * NUM_OF_ABC + 14]};
      double fnp4 = fnp3 * d12inv - fn3 * d12inv * d12inv;
      double fn4 = fn3 * d12inv;
      double s4[9] = {
        sum_fxyz[n * NUM_OF_ABC + 15], sum_fxyz[n * NUM_OF_ABC + 16],
        sum_fxyz[n * NUM_OF_ABC + 17], sum_fxyz[n * NUM_OF_ABC + 18],
        sum_fxyz[n * NUM_OF_ABC + 19], sum_fxyz[n * NUM_OF_ABC + 20],
        sum_fxyz[n * NUM_OF_ABC + 21], sum_fxyz[n * NUM_OF_ABC + 22],
        sum_fxyz[n * NUM_OF_ABC + 23]};
      get_f12_4body_134(
        d12, d12inv, fn, fnp, fn3, fnp3, fn4, fnp4,
        Fp[(L_index++) * n_max_angular_plus_1 + n], s1, s3, s4, r12, f12);
    }
  }
}

template <int L>
void accumulate_s_one(
  const double x12, const double y12, const double z12, const double fn, double* s)
{
  int s_index = L * L - 1;
  double z_pow[L + 1] = {1.0};
  for (int n = 1; n <= L; ++n) {
    z_pow[n] = z12 * z_pow[n - 1];
  }
  double real_part = x12;
  double imag_part = y12;
  for (int n1 = 0; n1 <= L; ++n1) {
    int n2_start = (L + n1) % 2 == 0 ? 0 : 1;
    double z_factor = 0.0;
    for (int n2 = n2_start; n2 <= L - n1; n2 += 2) {
      if (L == 1) {
        z_factor += Z_COEFFICIENT_1[n1][n2] * z_pow[n2];
      }
      if (L == 2) {
        z_factor += Z_COEFFICIENT_2[n1][n2] * z_pow[n2];
      }
      if (L == 3) {
        z_factor += Z_COEFFICIENT_3[n1][n2] * z_pow[n2];
      }
      if (L == 4) {
        z_factor += Z_COEFFICIENT_4[n1][n2] * z_pow[n2];
      }
      if (L == 5) {
        z_factor += Z_COEFFICIENT_5[n1][n2] * z_pow[n2];
      }
      if (L == 6) {
        z_factor += Z_COEFFICIENT_6[n1][n2] * z_pow[n2];
      }
      if (L == 7) {
        z_factor += Z_COEFFICIENT_7[n1][n2] * z_pow[n2];
      }
      if (L == 8) {
        z_factor += Z_COEFFICIENT_8[n1][n2] * z_pow[n2];
      }
    }
    z_factor *= fn;
    if (n1 == 0) {
      s[s_index++] += z_factor;
    } else {
      s[s_index++] += z_factor * real_part;
      s[s_index++] += z_factor * imag_part;
      complex_product(x12, y12, real_part, imag_part);
    }
  }
}

void accumulate_s(
  const int L_max, const double d12, double x12, double y12, double z12, const double fn, double* s)
{
  double d12inv = 1.0 / d12;
  x12 *= d12inv;
  y12 *= d12inv;
  z12 *= d12inv;
  double x12sq = x12 * x12;
  double y12sq = y12 * y12;
  double z12sq = z12 * z12;
  double x12sq_minus_y12sq = x12sq - y12sq;
  if (L_max >= 1) {
    s[0] += z12 * fn; // Y10
    s[1] += x12 * fn; // Y11_real
    s[2] += y12 * fn; // Y11_imag
  }
  if (L_max >= 2) {
    s[3] += (3.0 * z12sq - 1.0) * fn; // Y20
    s[4] += x12 * z12 * fn;           // Y21_real
    s[5] += y12 * z12 * fn;           // Y21_imag
    s[6] += x12sq_minus_y12sq * fn;   // Y22_real
    s[7] += 2.0 * x12 * y12 * fn;     // Y22_imag
  }
  if (L_max >= 3) {
    s[8] += (5.0 * z12sq - 3.0) * z12 * fn;            // Y30
    s[9] += (5.0 * z12sq - 1.0) * x12 * fn;            // Y31_real
    s[10] += (5.0 * z12sq - 1.0) * y12 * fn;           // Y31_imag
    s[11] += x12sq_minus_y12sq * z12 * fn;             // Y32_real
    s[12] += 2.0 * x12 * y12 * z12 * fn;               // Y32_imag
    s[13] += (x12 * x12 - 3.0 * y12 * y12) * x12 * fn; // Y33_real
    s[14] += (3.0 * x12 * x12 - y12 * y12) * y12 * fn; // Y33_imag
  }
  if (L_max >= 4) {
    s[15] += ((35.0 * z12sq - 30.0) * z12sq + 3.0) * fn;                         // Y40
    s[16] += (7.0 * z12sq - 3.0) * x12 * z12 * fn;                               // Y41_real
    s[17] += (7.0 * z12sq - 3.0) * y12 * z12 * fn;                               // Y41_imag
    s[18] += (7.0 * z12sq - 1.0) * x12sq_minus_y12sq * fn;                       // Y42_real
    s[19] += (7.0 * z12sq - 1.0) * x12 * y12 * 2.0 * fn;                         // Y42_imag
    s[20] += (x12sq - 3.0 * y12sq) * x12 * z12 * fn;                             // Y43_real
    s[21] += (3.0 * x12sq - y12sq) * y12 * z12 * fn;                             // Y43_imag
    s[22] += (x12sq_minus_y12sq * x12sq_minus_y12sq - 4.0 * x12sq * y12sq) * fn; // Y44_real
    s[23] += (4.0 * x12 * y12 * x12sq_minus_y12sq) * fn;                         // Y44_imag
  }
  if (L_max >= 5) {
    accumulate_s_one<5>(x12, y12, z12, fn, s);
  }
  if (L_max >= 6) {
    accumulate_s_one<6>(x12, y12, z12, fn, s);
  }
  if (L_max >= 7) {
    accumulate_s_one<7>(x12, y12, z12, fn, s);
  }
  if (L_max >= 8) {
    accumulate_s_one<8>(x12, y12, z12, fn, s);
  }
}

template <int L>
double find_q_one(const double* s)
{
  const int start_index = L * L - 1;
  const int num_terms = 2 * L + 1;
  double q = 0.0;
  for (int k = 1; k < num_terms; ++k) {
    q += C3B[start_index + k] * s[start_index + k] * s[start_index + k];
  }
  q *= 2.0;
  q += C3B[start_index] * s[start_index] * s[start_index];
  return q;
}

void find_q(
  const int L_max,
  const int has_q_222,
  const int has_q_1111,
  const int has_q_112,
  const int has_q_123,
  const int has_q_233,
  const int has_q_134,
  const int n_max_angular_plus_1,
  const int n,
  const double* s,
  double* q)
{
  if (L_max >= 1) {
    q[0 * n_max_angular_plus_1 + n] = find_q_one<1>(s);
  }
  if (L_max >= 2) {
    q[1 * n_max_angular_plus_1 + n] = find_q_one<2>(s);
  }
  if (L_max >= 3) {
    q[2 * n_max_angular_plus_1 + n] = find_q_one<3>(s);
  }
  if (L_max >= 4) {
    q[3 * n_max_angular_plus_1 + n] = find_q_one<4>(s);
  }
  if (L_max >= 5) {
    q[4 * n_max_angular_plus_1 + n] = find_q_one<5>(s);
  }
  if (L_max >= 6) {
    q[5 * n_max_angular_plus_1 + n] = find_q_one<6>(s);
  }
  if (L_max >= 7) {
    q[6 * n_max_angular_plus_1 + n] = find_q_one<7>(s);
  }
  if (L_max >= 8) {
    q[7 * n_max_angular_plus_1 + n] = find_q_one<8>(s);
  }

  int L_index = L_max;

  if (has_q_222) {
    q[(L_index++) * n_max_angular_plus_1 + n] =
      C4B[0] * s[3] * s[3] * s[3] + C4B[1] * s[3] * (s[4] * s[4] + s[5] * s[5]) +
      C4B[2] * s[3] * (s[6] * s[6] + s[7] * s[7]) + C4B[3] * s[6] * (s[5] * s[5] - s[4] * s[4]) +
      C4B[4] * s[4] * s[5] * s[7];
  }

  if (has_q_1111) {
    double s0_sq = s[0] * s[0];
    double s1_sq_plus_s2_sq = s[1] * s[1] + s[2] * s[2];
    q[(L_index++) * n_max_angular_plus_1 + n] = C5B[0] * s0_sq * s0_sq +
                                                C5B[1] * s0_sq * s1_sq_plus_s2_sq +
                                                C5B[2] * s1_sq_plus_s2_sq * s1_sq_plus_s2_sq;
  }

  if (has_q_112) {
    q[(L_index++) * n_max_angular_plus_1 + n] =
      C4B2[0] * s[0] * s[0] * s[3] + C4B2[1] * s[0] * (s[1] * s[4] + s[2] * s[5]) +
      C4B2[2] * s[3] * (s[1] * s[1] + s[2] * s[2]) +
      C4B2[3] * s[6] * (s[1] * s[1] - s[2] * s[2]) + C4B2[4] * s[1] * s[2] * s[7];
  }

  if (has_q_123) {
    double val = 0.0;
    val += C4B_123[6] *
           (s[12] * s[2] * s[4] - s[11] * s[2] * s[5] + s[1] * s[11] * s[4] + s[1] * s[12] * s[5]);
    val += C4B_123[5] * (s[0] * s[11] * s[6] + s[0] * s[12] * s[7]);
    val += C4B_123[3] *
           (s[14] * s[2] * s[6] - s[13] * s[2] * s[7] + s[1] * s[13] * s[6] + s[1] * s[14] * s[7]);
    val += C4B_123[4] * (s[10] * s[0] * s[5] + s[0] * s[4] * s[9]);
    val += C4B_123[1] * (s[10] * s[2] * s[3] + s[0] * s[3] * s[8] + s[1] * s[3] * s[9]);
    val +=
      C4B_123[0] * (s[10] * s[2] * s[6] - s[10] * s[1] * s[7] - s[2] * s[7] * s[9] - s[1] * s[6] * s[9]);
    val += C4B_123[2] * (-s[2] * s[5] * s[8] - s[1] * s[4] * s[8]);
    q[(L_index++) * n_max_angular_plus_1 + n] = val;
  }

  if (has_q_233) {
    double val = 0.0;
    val += C4B_233[0] * (s[3] * s[8] * s[8]);
    val += C4B_233[1] * (s[10] * s[10] * s[3] + s[3] * s[9] * s[9]);
    val += C4B_233[2] * (-s[10] * s[10] * s[6] + s[6] * s[9] * s[9]);
    val += C4B_233[3] * (s[4] * s[8] * s[9] + s[10] * s[5] * s[8]);
    val += C4B_233[4] * (-s[13] * s[13] * s[3] - s[14] * s[14] * s[3]);
    val += C4B_233[5] *
           (-s[14] * s[7] * s[9] - s[13] * s[6] * s[9] - s[10] * s[14] * s[6] + s[10] * s[13] * s[7]);
    val += C4B_233[6] * (s[10] * s[7] * s[9]);
    val += C4B_233[7] * (-s[11] * s[6] * s[8] - s[12] * s[7] * s[8]);
    val += C4B_233[8] *
           (s[11] * s[4] * s[9] + s[12] * s[5] * s[9] + s[10] * s[12] * s[4] - s[10] * s[11] * s[5]);
    val += C4B_233[9] *
           (s[12] * s[14] * s[4] + s[11] * s[14] * s[5] + s[13] * s[11] * s[4] - s[13] * s[12] * s[5]);
    q[(L_index++) * n_max_angular_plus_1 + n] = val;
  }

  if (has_q_134) {
    q[(L_index++) * n_max_angular_plus_1 + n] =
      C4B_134[0] * (-s[10] * s[15] * s[2] - s[1] * s[15] * s[9]) +
      C4B_134[1] * (s[0] * s[15] * s[8]) +
      C4B_134[2] * (-s[1] * s[13] * s[18] - s[1] * s[14] * s[19] -
                    s[2] * s[14] * s[18] + s[2] * s[13] * s[19]) +
      C4B_134[3] * (-s[10] * s[18] * s[2] + s[1] * s[10] * s[19] +
                    s[1] * s[18] * s[9] + s[2] * s[19] * s[9]) +
      C4B_134[4] * (s[1] * s[16] * s[8] + s[2] * s[17] * s[8]) +
      C4B_134[5] * (s[0] * s[10] * s[17] + s[0] * s[16] * s[9] -
                    s[1] * s[11] * s[16] - s[1] * s[12] * s[17] -
                    s[2] * s[12] * s[16] + s[2] * s[11] * s[17]) +
      C4B_134[6] * (s[1] * s[13] * s[22] + s[1] * s[14] * s[23] -
                    s[2] * s[14] * s[22] + s[2] * s[13] * s[23]) +
      C4B_134[7] * (s[0] * s[11] * s[18] + s[0] * s[12] * s[19]) +
      C4B_134[8] * (s[0] * s[13] * s[20] + s[0] * s[14] * s[21]) +
      C4B_134[9] * (s[1] * s[11] * s[20] + s[1] * s[12] * s[21] -
                    s[2] * s[12] * s[20] + s[2] * s[11] * s[21]);
  }
}

#ifdef USE_TABLE_FOR_RADIAL_FUNCTIONS
const int table_length = 2001;
const int table_segments = table_length - 1;
const double table_resolution = 0.0005;

void find_index_and_weight(
  const double d12_reduced,
  int& index_left,
  int& index_right,
  double& weight_left,
  double& weight_right)
{
  double d12_index = d12_reduced * table_segments;
  index_left = int(d12_index);
  if (index_left == table_segments) {
    --index_left;
  }
  index_right = index_left + 1;
  weight_right = d12_index - index_left;
  weight_left = 1.0 - weight_right;
}

void construct_table_radial_or_angular(
  const int num_types,
  const int num_types_sq,
  const int n_max,
  const int basis_size,
  const double* rc_type,
  const double* c,
  double* gn,
  double* gnp,
  const int smooth_cutoff = 1)
{
  for (int table_index = 0; table_index < table_length; ++table_index) {
    for (int t1 = 0; t1 < num_types; ++t1) {
      for (int t2 = 0; t2 < num_types; ++t2) {
        double rc = (rc_type[t1] + rc_type[t2]) * 0.5;
        double rcinv = 1.0 / rc;
        double d12 = table_index * table_resolution * rc;
        double fc12, fcp12;
        find_fc_and_fcp(rc, rcinv, d12, fc12, fcp12, smooth_cutoff);
        int t12 = t1 * num_types + t2;
        double fn12[MAX_NUM_N];
        double fnp12[MAX_NUM_N];
        find_fn_and_fnp(basis_size, rcinv, d12, fc12, fcp12, fn12, fnp12);
        for (int n = 0; n <= n_max; ++n) {
          double gn12 = 0.0;
          double gnp12 = 0.0;
          for (int k = 0; k <= basis_size; ++k) {
            int c_index = get_c_index(t12, n, k, n_max, basis_size);
            gn12 += fn12[k] * c[c_index];
            gnp12 += fnp12[k] * c[c_index];
          }
          int index_all = (table_index * num_types_sq + t12) * (n_max + 1) + n;
          gn[index_all] = gn12;
          gnp[index_all] = gnp12;
        }
      }
    }
  }
}
#endif

} 
