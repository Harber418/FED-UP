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
if (r<2.2){
    potential = 100;
}
else if (r> (3*sigma)){
    potential = 0;}

else {
    double base = sigma/r;
    double x = pow(base, 6);
    potential = 4*epsilon*(pow(x,2)-x);}
return potential;
}

//==========================================================================================
//for the Helmholtz free energy functional 
//F-tot = f_ideal + f_external 
//==========================================================================================
double F_ideal (vector<double> density ,double dx){
// dx/b * sum of all grid point ni(ln(ni)-1)
double total=0.0; 
for (int i = 0; i< density.size(); i++){
total += density[i]*(log(density[i])-1);
}
return total*dx/b;
}

double F_external (vector<double> density,vector<double> external_potential,double dx){
// dx *sum of all grid point vi * ni 
double total=0.0;
for (int i = 0; i< density.size(); i++){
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
for (int i = 0; i< density.size(); i++){
    gradiant.push_back(log(density[i])/b);
}
return gradiant;
}

vector<double> derivative_F_ext (vector<double> external_potential){
// this is just simply the external potential 
return external_potential;
}

vector<double> minimization (vector<double> density, vector<double> external_potential,double tollarance,double dx,double b){
double old = 1000;
float step = 0.01;
    for (int i =0;i<10000;i++){
        double free_energy =F_ideal(density, dx) + F_external( density, external_potential, dx);
        double diff =   old-free_energy;
        if (diff <= tollarance){
            printf("tollarance has been achived \n");
            break;
        }

        else
            {
            old = free_energy;
            printf("iteration %d with free energy %f \n",i,free_energy);
            vector<double> grad_id = derivative_F_id (density, b);
            vector<double> grad_ext = derivative_F_ext (external_potential);
            for (int i = 0; i < density.size(); i++) {
                density[i] -= step * (grad_id[i] + grad_ext[i]);
                if (density[i]<=0){
                    density[i]=0.001;}
            }
        }
    }
return density;
}


int main (){
    double  epsilon=1.8;
    double sigma=2.7;
    double tollarance = 1e-7;
    int grid_points = 1000000;
    //to find the difference between two grid points 
    double grid_max = 12;
    double dx = grid_max/(grid_points-1);
    vector<double> grid;
    for (double x = 0.0; x <= grid_max; x += dx) {
        grid.push_back(x); 
    }
    printf("the grid size is %d \n", (int)grid.size());

    //the density (with initial guess 1)
    vector<double> density;
    for (double x = 0.0; x <= grid_max; x += dx) {
        density.push_back(1); 
    }
    printf("the dennsity size is %d \n", (int)density.size());
    //now we set the external potenetial with 1 and the origin
    vector<double> external_potential;
    external_potential.push_back(100);
    for (double i = 1; i < grid_points; i ++) {
        double lj_i = lennard_johns(sigma, epsilon, 0,i,dx);
        external_potential.push_back(lj_i); 
    }
    //external_potential[500000]=1;
    printf("the ext potential size is %d \n", (int)external_potential.size());


    //now we minimize 
    vector<double> result = minimization(density, external_potential, tollarance, dx, b);
    //save data to a text file to be plotted later
    ofstream outfile("density_output.txt");
    for (size_t i = 0; i < grid.size(); i++) {
        outfile << grid[i] << " " << result[i] << "\n";
    }
    outfile.close();
    return 0;
}