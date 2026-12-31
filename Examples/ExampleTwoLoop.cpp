//ExampleTwoLoop.cpp

//Two-loop running, and running with the orders of 
//perturbation theory separated.

#include <iostream>
#include "RGESolver.h"
#include "RGESolverOrders.h"

int main() {

    double Lambda = 10000., muLow = 91.2; //GeV
    double C = 1. / (Lambda * Lambda);

    //One or two loops: the option must be set before the 
    //generation of the SM initial conditions 
    for (int loops = 1; loops <= 2; loops++) {
        RGESolver S;
        S.SetLoopOrder(loops);
        S.SetTwoLoopScheme("NDR"); //default, and the only one for now
        S.GenerateSMInitialConditions(Lambda, "UP", "Numeric");
        S.SetCoefficient("CHG", C);
        S.Evolve("Numeric", Lambda, muLow);
        std::cout << "CHG(muLow)/CHG(Lambda), " << loops << " loop(s): "
                << S.GetCoefficient("CHG") / C << std::endl;
    }

    //Orders separated. Two-loop running: evolution with two loops minus 
    //evolution with one loop. RGESolverOrders O(false) gives instead only 
    //the terms linear in the two-loop beta functions 
    RGESolverOrders O;
    O.GenerateSMInitialConditions(Lambda, "UP", "Numeric");
    O.SetCoefficient("CHG", C);
    //Optional: one-loop matching contribution, which runs only with one loop 
    O.SetCoefficientOneLoop("CHG", 0.01 * C);
    O.Evolve("Numeric", Lambda, muLow);
    std::cout << "tree level         : " << O.GetCoefficient(0, "CHG") / C << std::endl
            << "one-loop running   : " << O.GetCoefficient(1, "CHG") / C << std::endl
            << "two-loop running   : " << O.GetCoefficient(2, "CHG") / C << std::endl
            << "one-loop matching  : " << O.GetCoefficient(3, "CHG") / C << std::endl
            << "sum                : " << O.GetCoefficient(-1, "CHG") / C << std::endl;
    return 0;
}
