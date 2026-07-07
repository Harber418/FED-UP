//a worked example from the case study in the paper 
//Introduction to Classical Density Functional Theory by Computational Experiment
//https://arxiv.org/pdf/1401.1679v2

//Our objective is to compute the radial distribution function of such a fluid.
//Our problem, as presented here, will be treated in one dimension, i.e., as a purely radial problem.
#include <vector>
#include <iostream>
#include <fstream>
#include <cstdlib>
#include <ctime>
#include <cmath>
using namespace std;

const double kb = 1.38065 * pow(10,-26); //* Boltzmann constant in kJêK *L;
const double T = 300; //H* Temperature in K*L;
const double Na = 6.022 * pow(10,23); //H* Avogadro constant in mol-1 *L;
const double b = 1/(Na* kb *T); //H* Boltzmann factor in kJêmol *L;

double Euclidean_distance(double dx,int i,int j){
//takes index and returns r 
int diff = j-i;
return diff *dx;
}

double lennard_johns(double sigma,double epsilon, int i , int j,double dx){
double r = Euclidean_distance( dx,  i, j);
double potential;
if (r<2.2)
    potential = 100;

double base = sigma/r;
double x = pow(base, 6) ;
potential = 4*epsilon*(pow(x,2)-x);
return potential;
}

//==========================================================================================
//for the Helmholtz free energy functional 
//F-tot = f_ideal + f_external 
//==========================================================================================
double F_ideal (vector<double> density ,double dx){
// dx/b * sum of all grid point ni(ln(ni)-1)
double total=0.0; 
for (int i = 0; i<= density.size(); i++){
total += density[i]*(log(density[i])-1);
}
return total*dx/b;
}

double F_external (vector<double> density,vector<double> external_potential,double dx){
// dx *sum of all grid point vi * ni 
double total=0.0;
for (int i = 0; i<= density.size(); i++){
total += density[i]*external_potential[i];
}
return total*dx;
}
//==========================================================================================
//for the gradiant we take take the derivatives
//==========================================================================================
vector<double> derivative_F_id (vector<double> density,double b){
// d/dn of n(ln(n)-1) is just ln(n) with dx being removed to procuce a continuous functional 
vector<double> gradiant;
for (int i = 0; i<= density.size(); i++){
    gradiant[i] = log(density[i])/b;
}
return gradiant;
}

vector<double> derivative_F_ext (vector<double> density,double b){
// this is just simply the external potential 
vector<double> gradiant;
for (int i = 0; i<= density.size(); i++){
    gradiant[i] = log(density[i])/b;
}
return gradiant;
}


int main (){
    float epsilon=1.8;
    float sigma=2.7;
    int grid_points = 1000;
    //to find the difference between two grid points 
    double grid_max = 15;
    double dx = grid_max/(grid_points-1);
    vector<double> grid;
    for (double x = 0.0; x <= grid_max; x += dx) {
        grid.push_back(x); 
    }

    //the density (with initial guess 1)
    vector<double> density;
    for (double x = 0.0; x <= grid_max; x += dx) {
        grid.push_back(1); 
    }

    //now we set the external potenetial with 1 and the origin
    vector<double> external_potential;
    external_potential.push_back(1);
    for (double i = 0; i <= grid_points; i ++) {
        double lj_i = lennard_johns(sigma, epsilon, 0,i,dx);
        external_potential.push_back(lj_i); 
    }



    return 0;
}