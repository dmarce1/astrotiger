// One-based indices preserve the numbering in net90's generated expressions.
#pragma once

namespace nuclear::gpu90 {

struct Data {
    double a[92], z[92], be[92];
    unsigned char target[162], final[162], target1[162], target2[162], final1[162], final2[162];
    double fit[162][9], choose[92][25], q[162];
    double logtemp_rates[42], logrhoYe_rates[52], data_rate[2092][13];
};

struct Rates {
    double eff[162], l[162], deff[162], dl[162];
    double effe, deffe, deffedYe, Eneutr, dEneutr, dEneutrdYe;
    double effp, deffp, deffpdYe, Eaneutr, dEaneutr, dEaneutrdYe;
    double coulomb[92];
};

}    // namespace nuclear::gpu90
