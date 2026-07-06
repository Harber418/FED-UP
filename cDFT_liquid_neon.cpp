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
    double base = sigma/r;
    double x = pow(base, 6) ;
    return 4*epsilon*(pow(x,2)-x);
}

double F_ideal (vector<double> grid,double dx){
// dx/b * sum of all grid point ni(ln(ni)-1)
double total; 
for (int i = 0; i< 1000; i++){
total += grid[i]*log(grid[i]-1);
}
return total*dx/b;
}



int main (){
    float epsilon;
    float sigma;
    int grid_points = 1000;
    //to find the difference between two grid points 
    double grid_max = 15;
    double dx = grid_max/(grid_points-1);
    vector<double> grid;
    for (double x = 0.0; x <= grid_max; x += dx) {
        grid.push_back(x); 


    //for the Helmholtz free energy functional 
    //F-tot = f_ideal + f_external 
    double f_ideal ; // dx/b * sum of all grid point ni(ln(ni)-1)

    double f_external; // dx *sum of all grid point vi ni 
    vector<double> density ;
    for (double x = 0.0; x <= grid_max; x += dx) {
        density.push_back(x); 


}