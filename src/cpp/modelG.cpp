
/*
    modelG.cpp
    Both v and omega are set according to the experimental data.
*/

#include <iostream>
#include <fstream>
#include <sstream>
#include <cmath>
#include <random>
#include <list>
#include <vector>
#include <algorithm>
#include "lib/json.hpp"
#include "lib/abpSys.hpp"
#include "lib/euler_maruyama.hpp"
#include "lib/particle.hpp"
#include "lib/output.hpp"
using namespace std;
using json = nlohmann::json; 
#define _USE_MATH_DEFINES
double* VC; // heading speed (controled)
double* VF; // heading speed (flow)
double* VC2; // heading speed (post flow)
double* WC; // angular velocity (controlled)
double* WF; // angular velocity (flow)
double* WC2; // angular velocity (post flow)
int Nv; // # of bins in v-theta plot
int Nw; // # of bins in omega-theta plot
double TWOPI = (2*M_PI);

/*****************************************
 * Functions for set VC, VF, WC, WF
 *****************************************/
void read_csv_col(string filename, int col, int n, double* arr){
    /**
    * read n elements from col-th column from csv file. col-th start from 0
    */
    cerr << "start reading " + filename << endl;
    std::ifstream ifs(filename);
    std::string s;
    std::string t;
    
    int counter = 0;
    while (ifs.good())
    {
        getline(ifs,s);
        std::stringstream ss(s);
        
        getline(ss,t,','); // first col
        if (t[0] == '#')
        {
            continue;
        }
        
        if (!ss.good())
        {
            break;
        }
        
        for (int i = 0; i < col; i++)
        {
            getline(ss,t,',');
        }
        //cerr << t << endl;
        arr[counter] = stod(t);

        counter++;
        if (counter == n)
        {
            break;
        }
    }

    if (counter != n)
    {
        cerr << "Failed to read data from " + filename  << endl;
    }
    
    return;
}


/*****************************************
 * Define the dynamics of the particles
 ******************************************/

// par.p = {lambda, kappa_v}: natural freq. multiplier, coupling strength
// par.p_int = {f}: whether flow is on or off
// f = 0 for control cond., f = 1 for flow cond. 
// par.state = {x, y, theta}
void self_propel(Particle& par){
    // double th = par.state[2];
    // double omega0 = par.p.at(0);
    // double v0 = par.p.at(0);
    // par.update[0] += v0*cos(th); // x
    // par.update[1] += v0*sin(th); // y
    // //par.update[2] += omega0; // theta
}

void external(Particle& par){
    double th = fmod(par.state[2],TWOPI);
    int f = par.p_int.at(0);
    int index_v = Nv*th/TWOPI;
    int index_w = Nw*th/TWOPI;
    double lambda = par.p.at(0);
    // avoid index out of range
    if (index_v == Nv)
    {
        index_v = Nv - 1;
    }
    if (index_w == Nw)
    {
        index_w = Nw - 1;
    }
    
    
    if (f == 0) // without flow stimulation
    {
        par.update[0] += VC[index_v]*cos(th); // x
        par.update[1] += VC[index_v]*sin(th); // y
        par.update[2] += lambda*WC[index_w]; // theata    
    }else if (f == 1) // with flow stimulation
    {
        par.update[0] += VF[index_v]*cos(th); // x
        par.update[1] += VF[index_v]*sin(th); // y
        par.update[2] += lambda*WF[index_w]; // theata    
    }else{ // f==2, post flow
        par.update[0] += VC2[index_v]*cos(th); // x
        par.update[1] += VC2[index_v]*sin(th); // y
        par.update[2] += lambda*WC2[index_w]; // theata
    }
}

void influence(Particle& p2, Particle& p1){
        double kappa_v = p1.p.at(1);
        // double omega2 = p2.p.at(0);
        // double omega1 = p1.p.at(0);
        // p1.update[2] += kappa_v * (omega2 - omega1); // theta
        // p1.update[2] += 10; // theta
        //p1.update[0] += ( v0 * kappa_v * (1 + alpha* sin(th2 - th1 + beta)) )*cos(th1); // x
        //p1.update[1] += ( v0 * kappa_v * (1 + alpha* sin(th2 - th1 + beta)) )*sin(th1); // y
}


/***************************************
 * Main Loop
 ****************************************/
int main(int argc, char const *argv[])
{
    // check number of arguments
    if(argc != 3){
        cerr << "Error: illegal number of inputs." << endl 
        << "Usage: ./a.out parameters.json id" << endl;
        exit(0);
    }

    // read in command-line arguments
    ifstream ifs(argv[1]); 
    json j = json::parse(ifs);
    string id(argv[2]);

    // read in parameters
    cerr << "# start reading json file." << endl;
    int m = j["m"]; // number of state vars per particle
    int n  = j["n"]; // number of particle
    double l_x = j["l_x"]; // systen length (horizontal)
    double l_y = j["l_y"]; // system length (vertical)
    int ncell_x = j["ncell_x"]; // number of cells (horizontal direction)
    int ncell_y = j["ncell_y"]; // number of cells (vertical direction)
    double dt = j["dt"]; // time step
    double kappa_w = j["kappa_w"]; // interaction strength
    Nw = j["Nw"];
    Nv = j["Nv"];
    VF = (double*) malloc(sizeof(double)*Nv);
    VC2 = (double*) malloc(sizeof(double)*Nv);
    VC = (double*) malloc(sizeof(double)*Nv);
    WF = (double*) malloc(sizeof(double)*Nw);
    WC = (double*) malloc(sizeof(double)*Nw);
    WC2 = (double*) malloc(sizeof(double)*Nw);
    double cutoff = j["cutoff"];
    const double eta_x = j["eta_x"];
    const double eta_y = j["eta_y"];
    const double eta_th = j["eta_th"];
    const int output_step = j["output_step"];
    const int max_step = j["max_step"];
    const int seed = j["seed"];
    string datadir=j["datadir"];
    string vfname = j["vfname"]; // heading speed data for flow condition
    string vcname = j["vcname"]; // heading speed data for control condition
    string wfname = j["wfname"]; // angular velocity data for flow condition
    string wcname = j["wcname"]; // angular velocity data for control condition
    read_csv_col(vfname, 1, Nv, VF);
    read_csv_col(vcname, 1, Nv, VC);
    read_csv_col(wfname, 1, Nw, WF);
    read_csv_col(wcname, 1, Nw, WC);

    if (!j["vcname2"].is_null())
    {
        string vcname2 = j["vcname2"]; // heading speed data for post flow condition
        read_csv_col(vcname2, 1, Nv, VC2);    
    }else{
        read_csv_col(vcname, 1, Nv, VC2);
    }

    if (!j["wcname2"].is_null())
    {
        string wcname2 = j["wcname2"]; // angular velocity data for post flow condition
        read_csv_col(wcname2, 1, Nv, WC2);    
    }else{
        read_csv_col(wcname, 1, Nv, WC2);
    }

    // for (int i = 0; i < 72; i++)
    // {
    //     std::cerr << i << " " << VF[i] << " " << WF[i] << " " << VC[i] << " " << WC[i] << " " << VC2[i] << std::endl;
    // }

    int output_from;
    if (!j["output_from"].is_null()){
        output_from = j["output_from"];
    }else{
        output_from = 0;
    }

    int f_on = 0;
    int f_off = max_step;
    int f_off2 = max_step; // post flow
    if (j["f_on"].is_number())
    {
        f_on = j["f_on"];
    }
    if (j["f_off"].is_number())
    {
        f_off = j["f_off"];
    }
    if (j["f_off2"].is_number()) // flow off but increase heading speed.
    {
        f_off2 = j["f_off2"];
    }
    

    
    std::cerr << "# json file is successfully read." << endl;

    // initialize distribution
    mt19937 engine(seed); // random engine
    vector<normal_distribution<double>> dist={
        normal_distribution<double>(0.0, eta_x),
        normal_distribution<double>(0.0, eta_y),
        normal_distribution<double>(0.0, eta_th),
    };
    uniform_real_distribution<double> dist_init_x = uniform_real_distribution<double>(0.0, l_x);
    uniform_real_distribution<double> dist_init_y = uniform_real_distribution<double>(0.0, l_y);
    uniform_real_distribution<double> dist_init_th = uniform_real_distribution<double>(0.0, 2*M_PI);
    
    vector<double> lambdas(n);
    if (!j["lambda_std"].is_null())
    {
        double lambda_std = j["lambda_std"];
        normal_distribution<double> lambda_dist = normal_distribution<double>(1, lambda_std);
        for (int i = 0; i < n; i++)
        {
            lambdas.at(i) = lambda_dist(engine);
        }
        
    } else if (!j["lambdas"].is_null())
    {
        for (int i = 0; i < n; i++)
        {
               lambdas.at(i) = j["lambdas"][i];
        }
    } else if (!j["lambda_width"].is_null())
    {
        for (int i = 0; i < n; i++)
        {
            double lambda_width = j["lambda_width"];
            uniform_real_distribution<double> lambda_uniform_dist = uniform_real_distribution<double>(1-lambda_width,1+lambda_width);
            lambdas.at(i) = lambda_uniform_dist(engine);
        }
        
    } else{
        for (int i = 0; i < n; i++)
        {
            lambdas.at(i) = 1.0;
        }
    }
    stringstream fn_lambda;
    fn_lambda << datadir << "/" << argv[2] << "/lambda.json";
    dump_array(fn_lambda.str(),lambdas,n);
    // initialize particl list
    vector<Particle> pars{};
    pars.reserve(n);
    for (int i = 0; i < n; i++)
    {
        double x = dist_init_x(engine);
        double y = dist_init_y(engine);
        double th =dist_init_th(engine);
        pars.push_back(
            Particle(
                0, // cell index (dummy value)
                valarray<double>{x, y, th}, // state var
                valarray<double>(m), // array for updating state
                //vector<double>{omegas.at(i), v0, f_v, kappa_w}, // parameters (double)
                vector<double>{lambdas.at(i),kappa_w}, // coupling strength
                vector<int>{0})); // parameters (int) // f is set to be 1 after f_on steps
    }

    // for the case initial position is specified
    if (!j["x0"].is_null())
    {
        for (int i = 0; i < n; i++)
        {
               pars.at(i).state[0] = j["x0"][i];
        }
    }
    if (!j["y0"].is_null())
    {
        for (int i = 0; i < n; i++)
        {
               pars.at(i).state[1] = j["y0"][i];
        }
    }
    if (!j["theta0"].is_null())
    {
        for (int i = 0; i < n; i++)
        {
               pars.at(i).state[2] = j["theta0"][i];
        }
    }
    
    stringstream fn_init;
    fn_init << datadir << "/" << argv[2] << "/init.csv";
    std::ofstream ofs_init(fn_init.str());
    for (int i = 0; i < n; i++)
    {
        ofs_init << pars.at(i).state[0] << "," << pars.at(i).state[1] << "," << pars.at(i).state[2] << endl;
    }
    fn_init.str("");
    fn_init << datadir << "/" << argv[2] << "/vc.csv";
    dump_array(fn_init.str(), VC, Nv);
    fn_init.str("");
    fn_init << datadir << "/" << argv[2] << "/vf.csv";
    dump_array(fn_init.str(), VF, Nv);
    fn_init.str("");
    fn_init << datadir << "/" << argv[2] << "/vc2.csv";
    dump_array(fn_init.str(), VC2, Nv);
    fn_init.str("");
    fn_init << datadir << "/" << argv[2] << "/wc.csv";
    dump_array(fn_init.str(), WC, Nw);
    fn_init.str("");
    fn_init << datadir << "/" << argv[2] << "/wc2.csv";
    dump_array(fn_init.str(), WC2, Nw);
    fn_init.str("");
    fn_init << datadir << "/" << argv[2] << "/wf.csv";
    dump_array(fn_init.str(), WF, Nw);

 
    

    // initialize system
    AbpSys model(m, l_x, l_y, ncell_x, ncell_y, 0.0, dt, cutoff, engine, dist, pars, self_propel, external, influence);

    // output file
    stringstream fn_x, fn_y, fn_th, fn_omega, fn_param;
    fn_x << datadir << "/" << argv[2] << "/x.csv";
    fn_y << datadir << "/" << argv[2] << "/y.csv";
    fn_th << datadir << "/" << argv[2] << "/th.csv";
    fn_param << datadir << "/" << argv[2] << "/param.json";
    std::ofstream ofs_x(fn_x.str()), ofs_y(fn_y.str()), ofs_th(fn_th.str()),ofs_param(fn_param.str()); 
    dump_config(model, ofs_param);

    for (int i = 0; i < max_step; i++)
    {
        if (i == f_on) // flow on
        {
            cerr << "flow on, i=" << i << endl;
            for(auto &par: model.pars)
            {
                par.p_int.at(0) = 1;
            }
        }

        if (i == f_off) // flow off
        {
            cerr << "flow off, i=" << i << endl;
            for(auto &par: model.pars)
            {
                par.p_int.at(0) = 0;
            }
        }

        if (i == f_off2) // flow off but increase mean heading speed
        {
            cerr << "post flow, i=" << i << endl;
            for(auto &par: model.pars)
            {
                par.p_int.at(0) = 2;
            }
        }

        if((i%output_step) == 0){
            if (i > output_from)
            {
                dump(model, ofs_x, 0);
                dump(model, ofs_y, 1);
                dump(model, ofs_th, 2);    
            }            
        }
        evolve(model);
        
    }

    // for test
    stringstream fn_cell;
    fn_cell << datadir << "/" << argv[2] << "/cell.json";
    std::ofstream ofs_cell(fn_cell.str());
    dump_cells(model, ofs_cell);

    
    free(VC);
    free(VC2);
    free(VF);
    free(WF);
    free(WC);
    free(WC2);
    return 0;
}
