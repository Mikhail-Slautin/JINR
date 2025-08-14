// F_int_method2.cpp : Этот файл содержит функцию "main". Здесь начинается и заканчивается выполнение программы.
//

//
#include<iostream>
#include<fstream>
#include <stdlib.h>
#include<cmath>
#define _USE_MATH_DEFINES
#include <gsl/gsl_math.h>
#include <gsl/gsl_monte.h>
#include <gsl/gsl_monte_plain.h>
#include <gsl/gsl_monte_miser.h>
#include <gsl/gsl_monte_vegas.h>
using namespace std;

struct my_f_params { double Q2;double m;double mq;double b;double b1;double N; };
long double f1_res(double k0, double k, double costheta, double Q2, double m, double mq, double b, double b1)
{
    double q2 = -Q2;
    double eta = -q2 / (4 * m * m);
    return (k0-sqrt(8.0 * sqrt(eta) * k * costheta * m + 4.0 * b * b + 4.0 * k * k - q2) / 2.0
        );
}
long double f2_res(double k0, double k, double costheta, double Q2, double m, double mq, double b, double b1)
{
    double q2 = -Q2;
    double eta = -q2 / (4 * m * m);
    return (k0 + sqrt(8.0 * sqrt(eta) * k * costheta * m + 4.0 * b * b + 4.0 * k * k - q2) / 2.0
        );
}
long double f3_res(double k0, double k, double costheta, double Q2, double m, double mq, double b, double b1)
{
    double q2 = -Q2;
    double eta = -q2 / (4 * m * m);
    return (k0- sqrt(b * b + k * k));
}
long double f4_res(double k0, double k, double costheta, double Q2, double m, double mq, double b, double b1)
{
    double q2 = -Q2;
    double eta = -q2 / (4 * m * m);
    return (k0 + sqrt(b * b + k * k) );
}
long double f5_res(double k0, double k, double costheta, double Q2, double m, double mq, double b, double b1)
{
    double q2 = -Q2;
    double eta = -q2 / (4 * m * m);
    return (k0+sqrt(1.0 + eta) * m / 2.0 - sqrt(-4.0 * sqrt(eta) * k * costheta * m + m * m * eta + 4.0 *
        k * k + 4.0 * mq * mq) / 2.0);
}
long double f6_res(double k0, double k, double costheta, double Q2, double m, double mq, double b, double b1)
{
    double q2 = -Q2;
    double eta = -q2 / (4 * m * m);
    return (k0 + sqrt(1.0 + eta) * m / 2.0 + sqrt(-4.0 * sqrt(eta) * k * costheta * m + m * m * eta + 4.0 *
        k * k + 4.0 * mq * mq) / 2.0
        );
}
long double f7_res(double k0, double k, double costheta, double Q2, double m, double mq, double b, double b1)
{
    double q2 = -Q2;
    double eta = -q2 / (4 * m * m);
    return (k0-sqrt(b1 * b1 + k * k)
        );
}
long double f8_res(double k0, double k, double costheta, double Q2, double m, double mq, double b, double b1)
{
    double q2 = -Q2;
    double eta = -q2 / (4 * m * m);
    return (k0 + sqrt(b1 * b1 + k * k)
        );
}
long double f9_res(double k0, double k, double costheta, double Q2, double m, double mq, double b,double b1)
{
    double q2 = -Q2;
    double eta = -q2 / (4 * m * m);
    return (k0-sqrt(1.0 + eta) * m / 2.0 - sqrt(4.0 * sqrt(eta) * k * costheta * m + m * m * eta + 4.0 * k *
        k + 4.0 * mq * mq) / 2.0
    );
}
long double f10_res(double k0, double k, double costheta, double Q2, double m, double mq, double b, double b1)
{
    double q2 = -Q2;
    double eta = -q2 / (4 * m * m);
    return (k0-sqrt(1.0 + eta) * m / 2.0 + sqrt(4.0 * sqrt(eta) * k * costheta * m + m * m * eta + 4.0 * k *
        k + 4.0 * mq * mq) / 2.0
        );
}
long double f11_res(double k0, double k, double costheta, double Q2, double m, double mq, double b, double b1)
{
    double q2 = -Q2;
    double eta = -q2 / (4 * m * m);
    return (k0-sqrt(1.0 + eta) * m / 2.0 - sqrt(-4.0 * sqrt(eta) * k * costheta * m - 3.0 * m * m * eta +
        4.0 * k * k + 4.0 * mq * mq - q2) / 2.0
        );
}
long double f12_res(double k0, double k, double costheta, double Q2, double m, double mq, double b, double b1)
{
    double q2 = -Q2;
    double eta = -q2 / (4 * m * m);
    return (k0-sqrt(1.0 + eta) * m / 2.0 + sqrt(-4.0 * sqrt(eta) * k * costheta * m - 3.0 * m * m * eta +
        4.0 * k * k + 4.0 * mq * mq - q2) / 2.0

        );
}
long double f13_res(double k0, double k, double costheta, double Q2, double m, double mq, double b, double b1)
{
    double q2 = -Q2;
    double eta = -q2 / (4 * m * m);
    return (k0+sqrt(1.0 + eta) * m / 2.0 - sqrt(4.0 * sqrt(eta) * k * costheta * m - 3.0 * m * m * eta +
        4.0 * k * k + 4.0 * mq * mq - q2) / 2.0
        );
}
long double f14_res(double k0, double k, double costheta, double Q2, double m, double mq, double b, double b1)
{
    double q2 = -Q2;
    double eta = -q2 / (4 * m * m);
    return (k0+sqrt(1.0 + eta) * m / 2.0 + sqrt(4.0 * sqrt(eta) * k * costheta * m - 3.0 * m * m * eta +
        4.0 * k * k + 4.0 * mq * mq - q2) / 2.0
        );
}
long double f15_res(double k0, double k, double costheta, double Q2, double m, double mq, double b, double b1)
{
    double q2 = -Q2;
    double eta = -q2 / (4 * m * m);
    return (k0-sqrt(-8.0 * sqrt(eta) * k * costheta * m + 4.0 * b * b + 4.0 * k * k - q2) / 2.0
        );
}
long double f16_res(double k0, double k, double costheta, double Q2, double m, double mq, double b, double b1)
{
    double q2 = -Q2;
    double eta = -q2 / (4 * m * m);
    return (k0+sqrt(-8.0 * sqrt(eta) * k * costheta * m + 4.0 * b * b + 4.0 * k * k - q2) / 2.0
        );
}
double num1res(double k0, double k, double m, double mq)
{
    return(k0 * (-4 * (k0 * k0 - k * k) + m * m + 4 * mq * mq));
}

double g1_res(double* k, size_t dim, void* p)
{
    (void)(dim);
    struct my_f_params* fp = (struct my_f_params*)p;
    /*double* k = new double[2];
    k[0] = x[0] / (1 - x[0]);
    k[1] = x[1];*/
    double q2 = -fp->Q2;
    double eta = -q2 / (4 * fp->m * fp->m);
    double N21 = -0.00596821;
    double N22 = -0.0175172;
    double N23 = -0.00325021;
    //(1 - x[0])* (1 - x[0])*
    double k01 = sqrt(8.0 * sqrt(eta) * k[0] * k[1] * fp->m + 4.0 * fp->b * fp->b + 4.0 * k[0] * k[0] - q2) / 2.0;
    //double num1 = -4 * (k01 * k01 - k[0] * k[0]) + fp->m * fp->m + 4 * fp->mq * fp->mq;
    long  double res1 = ( num1res(k01,k[0],fp->m,fp->mq)*k[0] * k[0]  / ((f2_res(k01, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f3_res(k01, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f4_res(k01, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f5_res(k01, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f6_res(k01, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f7_res(k01, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f8_res(k01, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f9_res(k01, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f10_res(k01, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1))));
   
    //double k02= -sqrt(8.0 * sqrt(eta) * k[0] * k[1] * fp->m + 4.0 * fp->b * fp->b + 4.0 * k[0] * k[0] - q2) / 2.0;
    //long  double res2 = (k[0] * k[0] / ((f1_res(k02, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f3_res(k02, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f4_res(k02, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f5_res(k02, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f6_res(k02, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f7_res(k02, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f8_res(k02, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f9_res(k02, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f10_res(k02, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1))));

    double k03 = sqrt(fp->b * fp->b + k[0] * k[0]);
    //double num3 = -4 * (k03 * k03 - k[0] * k[0]) + fp->m * fp->m + 4 * fp->mq * fp->mq;
    long  double res3 = (num1res(k03, k[0], fp->m, fp->mq) *k[0] * k[0] / ((f1_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f2_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f4_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f5_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f6_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f7_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f8_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f9_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f10_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1))));

    //double k04 = -sqrt(fp->b * fp->b + k[0] * k[0]);
    //long  double res4 = (k[0] * k[0] / ((f1_res(k04, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f3_res(k04, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f2_res(k04, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f5_res(k04, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f6_res(k04, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f7_res(k04, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f8_res(k04, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f9_res(k04, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f10_res(k04, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1))));

    double k05 = -sqrt(1.0 + eta) * fp->m / 2.0 + sqrt(-4.0 * sqrt(eta) * k[0] * k[1] * fp->m + fp->m * fp->m * eta + 4.0 *
        k[0] * k[0] + 4.0 * fp->mq * fp->mq) / 2.0;
    //double num5 = -4 * (k05 * k05 - k[0] * k[0]) + fp->m * fp->m + 4 * fp->mq * fp->mq;
    long  double res5 = (num1res(k05, k[0], fp->m, fp->mq) * k[0] * k[0] / ((f1_res(k05, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f3_res(k05, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f4_res(k05, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f2_res(k05, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f6_res(k05, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f7_res(k05, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f8_res(k05, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f9_res(k05, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f10_res(k05, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1))));

    //double k06 = -sqrt(1.0 + eta) * fp->m / 2.0 - sqrt(-4.0 * sqrt(eta) * k[0] * k[1] * fp->m + fp->m * fp->m * eta + 4.0 *
    //    k[0] * k[0] + 4.0 * fp->mq * fp->mq) / 2.0;
    //long  double res6 = (k[0] * k[0] / ((f1_res(k06, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f3_res(k06, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f4_res(k06, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f5_res(k06, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f2_res(k06, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f7_res(k06, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f8_res(k06, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f9_res(k06, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f10_res(k06, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1))));

    double k07 = sqrt(fp->b1 * fp->b1 + k[0] * k[0]);
   // double num7 = -4 * (k07 * k07 - k[0] * k[0]) + fp->m * fp->m + 4 * fp->mq * fp->mq;
    long  double res7 = (num1res(k07, k[0], fp->m, fp->mq) * k[0] * k[0]  / ((f1_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f3_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f4_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f5_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f6_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f2_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f8_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f9_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f10_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1))));

    //double k08 = -sqrt(fp->b1 * fp->b1 + k[0] * k[0]);
    //long  double res8 = (k[0] * k[0] / ((f1_res(k08, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f3_res(k08, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f4_res(k08, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f5_res(k08, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f6_res(k08, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f7_res(k08, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f2_res(k08, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f9_res(k08, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f10_res(k08, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1))));

    double k09 = sqrt(1.0 + eta) * fp->m / 2.0 + sqrt(4.0 * sqrt(eta) * k[0] * k[1] * fp->m + fp->m * fp->m * eta + 4.0 * k[0] *
        k[0] + 4.0 * fp->mq * fp->mq) / 2.0;
    //double num9 = -4 * (k09 * k09 - k[0] * k[0]) + fp->m * fp->m + 4 * fp->mq * fp->mq;
    long  double res9 = (num1res(k09, k[0], fp->m, fp->mq) * k[0] * k[0]  / ((f1_res(k09, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f3_res(k09, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f4_res(k09, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f5_res(k09, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f6_res(k09, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f7_res(k09, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f8_res(k09, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f2_res(k09, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f10_res(k09, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1))));

    //double k010= sqrt(1.0 + eta) * fp->m / 2.0 - sqrt(4.0 * sqrt(eta) * k[0] * k[1] * fp->m + fp->m * fp->m * eta + 4.0 * k[0] *
    //    k[0] + 2.0 * fp->m * fp->m + 4.0 * fp->mq * fp->mq) / 2.0;
    //long  double res10 = (k[0] * k[0] / ((f1_res(k010, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f3_res(k010, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f4_res(k010, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f5_res(k010, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f6_res(k010, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f7_res(k010, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f8_res(k010, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f9_res(k010, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f2_res(k010, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1))));

    long double sum = res1 + res3 + res5 + res7 + res9;
    return (8*M_PI*M_PI*sum*fp->N) / ((2 * fp->m * sqrt(1 + eta)));
    }
double g2_res(double* k, size_t dim, void* p)
{

    (void)(dim);
    struct my_f_params* fp = (struct my_f_params*)p;
    /*double* k = new double[2];
    k[0] = x[0] / (1 - x[0]);
    k[1] = x[1];*/
    double q2 = -fp->Q2;
    double eta = -q2 / (4 * fp->m * fp->m);
    double pq = fp->m * fp->m * 2 * eta;
    double N21 = -0.00596821;
    double N22 = -0.0175172;
    double N23 = -0.00325021;
    //(1 - x[0]) * (1 - x[0]) * 
    double k03 = sqrt(fp->b * fp->b + k[0] * k[0]);
    //double num3 = 2 * pq - 4 * (k03 * k03 - k[0] * k[0]) + q2 + fp->m * fp->m + 4 * fp->mq * fp->mq;
    long  double res3 = (num1res(k03, k[0], fp->m, fp->mq) * k[0] * k[0]  / ((f11_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f12_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f8_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f4_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f13_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f14_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f15_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f16_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f7_res(k03, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1))));

    //double k04 = -sqrt(fp->b * fp->b + k[0] * k[0]);
    double k07 = sqrt(fp->b1 * fp->b1 + k[0] * k[0]);
    //double num7 = 2 * pq - 4 * (k07 * k07 - k[0] * k[0]) + q2 + fp->m * fp->m + 4 * fp->mq * fp->mq;
    long  double res7 = (num1res(k07, k[0], fp->m, fp->mq) * k[0] * k[0] / ((f11_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f12_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f8_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f4_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f13_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f14_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f15_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f16_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f3_res(k07, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1))));

    //double k08 = -sqrt(fp->b1 * fp->b1 + k[0] * k[0]);
    double k011 = sqrt(1.0 + eta) * fp->m / 2.0 + sqrt(-4.0 * sqrt(eta) * k[0] * k[1] * fp->m - 3.0 * fp->m * fp->m * eta +
        4.0 * k[0] * k[0] + 4.0 * fp->mq * fp->mq - q2) / 2.0;
    //double num11 = 2 * pq - 4 * (k011 * k011 - k[0] * k[0]) + q2 + fp->m * fp->m + 4 * fp->mq * fp->mq;
    long  double res11 = (num1res(k011, k[0], fp->m, fp->mq) * k[0] * k[0]  / ((f3_res(k011, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f12_res(k011, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f8_res(k011, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f4_res(k011, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f13_res(k011, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f14_res(k011, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f15_res(k011, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f16_res(k011, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f7_res(k011, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1))));

    //double k012 = sqrt(1.0 + eta) * fp->m / 2.0 - sqrt(-4.0 * sqrt(eta) * k[0] * k[1] * fp->m - 3.0 * fp->m * fp->m * eta +
    //    4.0 * k[0] * k[0] + 4.0 * fp->mq * fp->mq - q2) / 2.0;
    double k013 = -sqrt(1.0 + eta) * fp->m / 2.0 + sqrt(4.0 * sqrt(eta) * k[0] * k[1] * fp->m - 3.0 * fp->m * fp->m * eta +
        4.0 * k[0] * k[0] + 4.0 * fp->mq * fp->mq - q2) / 2.0;
    //double num13 = 2 * pq - 4 * (k013 * k013 - k[0] * k[0]) + q2 + fp->m * fp->m + 4 * fp->mq * fp->mq;
    long  double res13 = (num1res(k013, k[0], fp->m, fp->mq) * k[0] * k[0]  / ((f11_res(k013, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f12_res(k013, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f8_res(k013, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f4_res(k013, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f3_res(k013, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f14_res(k013, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f15_res(k013, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f16_res(k013, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f7_res(k013, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1))));

    //double k014 = -sqrt(1.0 + eta) * fp->m / 2.0 - sqrt(4.0 * sqrt(eta) * k[0] * k[1] * fp->m - 3.0 * fp->m * fp->m * eta +
    //    4.0 * k[0] * k[0] + 4.0 * fp->mq * fp->mq - q2) / 2.0;
    double k015 = sqrt(-8.0 * sqrt(eta) * k[0] * k[1] * fp->m + 4.0 * fp->b * fp->b + 4.0 * k[0] * k[0] - q2) / 2.0;
  // double num15 = 2 * pq - 4 * (k015 * k015 - k[0] * k[0]) + q2 + fp->m * fp->m + 4 * fp->mq * fp->mq;
    long  double res15 = (num1res(k015, k[0], fp->m, fp->mq) * k[0] * k[0]  / ((f11_res(k015, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f12_res(k015, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f8_res(k015, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f4_res(k015, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f13_res(k015, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f14_res(k015, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f3_res(k015, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f16_res(k015, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1)) * (f7_res(k015, k[0], k[1], fp->Q2, fp->m, fp->mq, fp->b, fp->b1))));

    //double k016 = -sqrt(-8.0 * sqrt(eta) * k[0] * k[0] * fp->m + 4.0 * fp->b * fp->b + 4.0 * k[0] * k[0] - q2) / 2.0;
    

    long double sum = res3 + res7 + res11 + res13 + res15;
    return (8 * M_PI * M_PI * sum*fp->N )/((2 * fp->m * sqrt(1 + eta)) );
}
double g1_f(double* x, size_t dim, void* p)
{
    (void)(dim);

    struct my_f_params* fp = (struct my_f_params*)p;
    double N21 = -0.00596821;
    double N22 = -0.0175172;
    double N23 = -0.00325021;
    double q2 = -fp->Q2;
    double eta = -q2 / (4 * fp->m * fp->m);
    double pq = fp->m * fp->m * 2 * eta;
    double l2 = 0.25 * (q2 * x[0] * x[0] + 2 * pq * x[0] * (x[2] - (1 - x[0] - x[1] - x[2] - x[3])) + fp->m * fp->m * (x[2] - (1 - x[0] - x[1] - x[2] - x[3])) * (x[2] - (1 - x[0] - x[1] - x[2] - x[3])));
    //double l2 = x[2] * x[2] * fp->m * fp->m / 4.0 - x[2] * fp->m * fp->m * (1 - x[0] - x[1] - x[2] - x[3]) / 2.0 - x[2] * q2 * x[0] / 4.0 + (1 - x[0] - x[1] - x[2] - x[3]) * (1 - x[0] - x[1] - x[2] - x[3]) * fp->m * fp->m / 4.0 +
      //  (1 - x[0] - x[1] - x[2] - x[3]) * q2 * x[0] / 4.0 + x[0] * x[0] * q2 / 4.0;

    //double D = 0.25 * q2 * x[0] - fp->b * fp->b * (x[0] + x[1] + x[3]) + (0.25 * fp->m * fp->m - fp->mq * fp->mq) * (x[2] + (1 - x[0] - x[1] - x[2] - x[3]));
    double D= (-x[2] - (1 - x[0] - x[1] - x[2] - x[3])) * fp->mq * fp->mq + (x[2] / 4.0 + (1 - x[0] - x[1] - x[2] - x[3]) / 4.0) * fp->m * fp->m + x[0] * q2 / 4.0 - x[0] * fp->b * fp->b - fp->b * fp->b * x[1] - fp->b * fp->b * x[3];
    //double D = (-x[2] - x[3]) * fp->b * fp->b + (-x[0] - x[1]) * fp->b * fp->b + (x[2] / 4.0 + (1 - x[0] - x[1] - x[2] - x[3]) / 4.0) * fp->m * fp->m + x[0] * q2 / 4.0 -
      //  (1 - x[0] - x[1] - x[2] - x[3] - x[4]) * fp->mq * fp->mq;
    double p0 = fp->m * sqrt(1 + eta);
    double l0 = -0.5 * p0 * (x[2] - (1 - x[0] - x[1] - x[2] - x[3]));
    double k0kk = l0 * (l2 + 3.0 * (D - l2) / 2.0);
    double numerator = -4 * k0kk + l0 * fp->m * fp->m + 4 * l0 * fp->mq * fp->mq;
    if (x[1] > 1 - x[0])
    {
        return 0;
    }
    if (x[2] > 1 - x[0] - x[1])
    {
        return 0;
    }
    if (x[3] > 1 - x[0] - x[1] - x[2])
    {
        return 0;
    }

    else
    {
        return (-2 * M_PI * M_PI*fp->N*numerator / ((D - l2) * (D - l2) * (D - l2) *(2 * fp->m * sqrt(1 + eta))));
        //*numerator*fp->N
        //* (2 * fp->m * sqrt(1 + eta))* (2 * fp->m * sqrt(1 + eta))
    }

}
double g2_f(double* x, size_t dim, void* p)
{
    (void)(dim);

    struct my_f_params* fp = (struct my_f_params*)p;
    double N21 = -0.00596821;
    double N22 = -0.0175172;
    double N23 = -0.00325021;
    double q2 = -fp->Q2;
    double eta = -q2 / (4 * fp->m * fp->m);
    double pq = fp->m * fp->m * 2 * eta;
    double l2 = 0.25 * (fp->m * fp->m * (x[2] - x[0]) * (x[2] - x[0]) + 2 * pq * (x[2] - x[0]) * (x[2] - x[0] - x[3]) + q2 * (x[2] - x[0] - x[3]) * (x[2] - x[0] - x[3]));
    //double l2 = x[2] * q2 * (1 - x[0] - x[1] - x[2] - x[3]) / 4.0 + (1 - x[0] - x[1] - x[2] - x[3]) * q2 * x[0] / 4.0 - x[0] * fp->m * fp->m * x[2] / 2.0 + (1 - x[0] - x[1] - x[2] - x[3]) * (1 - x[0] - x[1] - x[2] - x[3]) * q2 / 4.0 + x[0] * x[0] * fp->m *
        fp->m / 4.0 + x[2] * x[2] * fp->m * fp->m / 4.0;


    //double D = (0.25 * fp->m * fp->m - fp->mq * fp->mq) * (x[0] + x[2]) + 0.5 * pq * (x[0] + x[2]) + 0.25 * q2 * (x[0] + x[2] + x[3]) - fp->b * fp->b * (x[1] + x[3] + (1 - x[0] - x[1] - x[2] - x[3]));
    double D = (x[0] / 2.0 + x[2] / 2.0) * pq + (-x[0] - x[2]) * fp->mq * fp->mq + (x[0] / 4.0 + x[2] / 4.0) * fp->m * fp->m + x[0] * q2 / 4.0 - fp->b * fp->b *
        x[1] + x[2] * q2 / 4.0 + x[3] * q2 / 4.0 - x[3] * fp->b * fp->b - fp->b1 * fp->b1 * (1 - x[0] - x[1] - x[2] - x[3]);
    //double D = (-x[2] - x[3]) * fp->b * fp->b + (-x[0] - x[1]) * fp->b * fp->b + (x[0] / 4.0 + x[2] / 4.0) * fp->m * fp->m + (1-x[0]-x[1]-x[2]-x[3]) * q2 / 4.0 -
        (1 - x[0] - x[1] - x[2] - x[3]) * fp->mq * fp->mq;
    double p0 = fp->m * sqrt(1 + eta);
    double l0 = -0.5 * p0 * (x[2]-x[0]);
    double k0kk = l0 * (l2 + 3.0 * (D - l2) / 2.0);
    double numerator = -4 * k0kk + l0 * fp->m * fp->m + 4 * l0 * fp->mq * fp->mq;
    //double numerator = l0 * 2 * pq - 4 * k0kk + l0 * q2 + l0 * fp->m * fp->m + 4 * l0 * fp->mq * fp->mq;
    if (x[1] > 1 - x[0])
    {
        return 0;
    }
    if (x[2] > 1 - x[0] - x[1])
    {
        return 0;
    }
    if (x[3] > 1 - x[0] - x[1] - x[2])
    {
        return 0;
    }

    else
    {
        return (-2 * M_PI * M_PI*fp->N*numerator  / ((D - l2) * (D - l2) * (D - l2) * (2 * fp->m * sqrt(1 + eta))));
        //*numerator*fp->N
        //* (2 * fp->m * sqrt(1 + eta))* (2 * fp->m * sqrt(1 + eta))
    }

}

int main()
{
    double res1_f, err1_f, res2_f, err2_f;
    double xl_f[4] = { 0,0,0,0 };
    double xu_f[4] = { 1,1,1,1 };
    double res1, err1, res2, err2;
    double xl_res[2] = { 0,0 };
    double xu_res[2] = { 5,1 };
    const gsl_rng_type* T;
    gsl_rng* r;

    gsl_rng_env_setup();

    T = gsl_rng_default;
    r = gsl_rng_alloc(T);
    double m = 0.14;
    double mq = 0.3;
    double b = 0.5;
    double b1 = 0.5001;
    double N21 = -0.00596821;
    double N22 = -0.0175172;
    double N23 = -0.00325021;
    //for (double Q2 = 1e-5;Q2 < 10.1;Q2 += 0.1)
    //{
    //    struct my_f_params params = { Q2,m,mq,b,b1,N23 };
    //    {

    //        gsl_monte_vegas_state* s1 = gsl_monte_vegas_alloc(2);
    //        gsl_monte_function G1 = { &g1_res , 2,&params };
    //        gsl_monte_vegas_integrate(&G1, xl_res, xu_res, 2, 10000, r, s1,
    //            &res1, &err1);
    //        do
    //        {
    //            gsl_monte_vegas_integrate(&G1, xl_res, xu_res, 2, 10000, r, s1,
    //                &res1, &err1);
    //        } while (fabs(gsl_monte_vegas_chisq(s1) - 1.0) > 0.5);


    //    }
    //    {
    //        gsl_monte_vegas_state* s2 = gsl_monte_vegas_alloc(2);
    //        gsl_monte_function G2 = { &g2_res , 2,&params };
    //        gsl_monte_vegas_integrate(&G2, xl_res, xu_res, 2, 10000, r, s2,
    //            &res2, &err2);
    //        do
    //        {
    //            gsl_monte_vegas_integrate(&G2, xl_res, xu_res, 2, 10000, r, s2,
    //                &res2, &err2);
    //        } while (fabs(gsl_monte_vegas_chisq(s2) - 1.0) > 0.5);
    //    }
    //    cout << Q2 << " " << res1 + res2 << endl;
    //}

    for (double Q2 = 1e-5;Q2 < 10.1;Q2 += 0.5)
    {
        struct my_f_params params = { Q2,m,mq,b,b1,N21 };
        {

            gsl_monte_vegas_state* s1f = gsl_monte_vegas_alloc(4);
            gsl_monte_function G1f = { &g1_f , 4,&params };
            gsl_monte_vegas_integrate(&G1f, xl_f, xu_f, 4, 100000, r, s1f,
                &res1_f, &err1_f);
            do
            {
                gsl_monte_vegas_integrate(&G1f, xl_f, xu_f, 4, 100000, r, s1f,
                    &res1_f, &err1_f);
            } while (fabs(gsl_monte_vegas_chisq(s1f) - 1.0) > 0.5);


        }
        {
            gsl_monte_vegas_state* s2f = gsl_monte_vegas_alloc(4);
            gsl_monte_function G2f = { &g2_f , 4,&params };
            gsl_monte_vegas_integrate(&G2f, xl_f, xu_f, 4, 100000, r, s2f,
                &res2_f, &err2_f);
            do
            {
                gsl_monte_vegas_integrate(&G2f, xl_f, xu_f, 4, 100000, r, s2f,
                    &res2_f, &err2_f);
            } while (fabs(gsl_monte_vegas_chisq(s2f) - 1.0) > 0.5);
        }
        cout << Q2 << " " << res1_f+res2_f << endl;
    }
    return 0;
}
   

// Запуск программы: CTRL+F5 или меню "Отладка" > "Запуск без отладки"
// Отладка программы: F5 или меню "Отладка" > "Запустить отладку"

// Советы по началу работы 
//   1. В окне обозревателя решений можно добавлять файлы и управлять ими.
//   2. В окне Team Explorer можно подключиться к системе управления версиями.
//   3. В окне "Выходные данные" можно просматривать выходные данные сборки и другие сообщения.
//   4. В окне "Список ошибок" можно просматривать ошибки.
//   5. Последовательно выберите пункты меню "Проект" > "Добавить новый элемент", чтобы создать файлы кода, или "Проект" > "Добавить существующий элемент", чтобы добавить в проект существующие файлы кода.
//   6. Чтобы снова открыть этот проект позже, выберите пункты меню "Файл" > "Открыть" > "Проект" и выберите SLN-файл.
