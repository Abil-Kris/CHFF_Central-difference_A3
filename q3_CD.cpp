#include <iostream>
#include <vector>
#include <iomanip>
#include <cmath>

using namespace std;

void vector_assign(vector<double>& D_0, vector<double>& D_p1, vector<double>& D_p2, 
                   vector<double>& D_n1, vector<double>& D_n2, int grids, int n1, vector<double>& B_source) {

    double cndt, rho, length;
    double delta_x, delta_y;
    double de, dw, dn, ds;
    double fe, fw, fn, fs;
    double ae, aw, an, as;
    double x, y;
    cout << "Enter the value of density :";
    cin >> rho;
    cout << "Enter the value of length :";
    cin >> length;
    cout << "Insert conductivity :";
    cin >> cndt;
    delta_x = length / double(grids);
    delta_y = delta_x;

    de = cndt * delta_y / delta_x;
    dw = cndt * delta_y / delta_x;
    dn = cndt * delta_x / delta_y;
    ds = cndt * delta_x / delta_y;

    for ( int i =0; i < grids; ++i) {
        for(int j =0; j < grids; ++j) {

                    x = (j + 0.5) * delta_x;
                    y = (i + 0.5) * delta_y;

                    double u_e = (x + delta_x/2.0) * (x + delta_x/2.0) + 1.0;
                    double u_w = (x - delta_x/2.0) * (x - delta_x/2.0) + 1.0;
                    double v_n = (y + delta_y/2.0) * (y + delta_y/2.0) + 1.0;
                    double v_s = (y - delta_y/2.0) * (y - delta_y/2.0) + 1.0;

                    fe = rho * u_e * delta_y;
                    fw = rho * u_w * delta_y;
                    fn = rho * v_n * delta_x;
                    fs = rho * v_s * delta_x;

                    ae = de - fe/2.0;
                    aw = dw + fw/2.0;
                    an = dn - fn/2.0;
                    as = ds + fs/2.0;

                    if (i == 0 && j==0) {
                        D_p1[i*grids+j] = -1.0 * ae;
                        D_p2[i*grids+j] = -1.0 * an;
                        D_n1[i*grids+j] = 0.0;
                        D_n2[i*grids+j] = 0.0;
                        D_0[i*grids+j] = ae + an + fe + fn + 2.0 * dw + 2.0 * ds;
                        B_source[i*grids+j] = 0.5 * 4.0 * (x + y) * delta_x * delta_y + 2.0 * ds + fs;
                    }
                    else if (i == 0 && j == grids - 1) {
                        D_p1[i*grids+j] = 0.0;
                        D_p2[i*grids+j] = -1.0 * an;
                        D_n1[i*grids+j] = -1.0 * aw;
                        D_n2[i*grids+j] = 0.0;
                        D_0[i*grids+j] = aw + an - fw + fn + 2.0 * ds + fe;
                        B_source[i*grids+j] = 0.5 * 4.0 * (x + y) * delta_x * delta_y + 2.0 * ds + fs;
                   }
                    else if (i == grids - 1 && j == 0) {
                        D_p1[i*grids+j] = -1.0 * ae;
                        D_p2[i*grids+j] = 0.0;
                        D_n1[i*grids+j] = 0.0;
                        D_n2[i*grids+j] = -1.0 * as;
                        D_0[i*grids+j] = ae + as + fe - fs + fn + 2.0 * dw;
                        B_source[i*grids+j] = 0.5 * 4.0 * (x + y) * delta_x * delta_y;
                    }
                    else if (i == grids - 1 && j == grids - 1) {
                        D_p1[i*grids+j] = 0.0;
                        D_p2[i*grids+j] = 0.0;
                        D_n1[i*grids+j] = -1 * aw;
                        D_n2[i*grids+j] = -1 * as;
                        D_0[i*grids+j] = aw + as - fs -fw + fn + fe;
                        B_source[i*grids+j] = 0.5 * 4.0 * (x + y) * delta_x * delta_y;
                    }
                    else if ( i == 0 && j!=0 && j != grids - 1) {
                        D_p1[i*grids+j] = -1 * ae;
                        D_p2[i*grids+j] = -1 * an;
                        D_n1[i*grids+j] = -1 * aw;
                        D_n2[i*grids+j] = 0.0;
                        D_0[i*grids+j] = ae + an + aw + fe - fw + fn + 2.0 * ds;
                        B_source[i*grids+j] = 0.5 * 4.0 * (x + y) * delta_x * delta_y + 2.0 * ds + fs;
                    }
                    else if ( j == 0 && i!=0 && i != grids - 1) {
                        D_p1[i*grids+j] = -1 * ae;
                        D_p2[i*grids+j] = -1 * an;
                        D_n1[i*grids+j] = 0.0;
                        D_n2[i*grids+j] = -1 * as;
                        D_0[i*grids+j] = ae + an + as + fe - fs + fn + 2.0 * dw;
                        B_source[i*grids+j] = 0.5 * 4.0 * (x + y) * delta_x * delta_y;
                    }
                    else if ( j == grids - 1 && i!=0 && i!= grids - 1) {
                        D_p1[i*grids+j] = 0.0;
                        D_p2[i*grids+j] = -1 * an;
                        D_n1[i*grids+j] = -1 * aw;
                        D_n2[i*grids+j] = -1 * as;
                        D_0[i*grids+j] = aw + an + as - fw + fn - fs + fe;
                        B_source[i*grids+j] = 0.5 * 4.0 * (x + y) * delta_x * delta_y;
                    }
                    else if ( i == grids - 1 && j!=0 && j != grids - 1) {
                        D_p1[i*grids+j] = -1 * ae;
                        D_p2[i*grids+j] = 0.0;
                        D_n1[i*grids+j] = -1 * aw;
                        D_n2[i*grids+j] = -1 * as;
                        D_0[i*grids+j] = ae + aw + as + fe - fw -fs + fn;
                        B_source[i*grids+j] = 0.5 * 4.0 * (x + y) * delta_x * delta_y;
                    }
                    else {
                        D_p1[i*grids+j] = -1 * ae;
                        D_p2[i*grids+j] = -1 * an;
                        D_n1[i*grids+j] = -1 * aw;
                        D_n2[i*grids+j] = -1 * as;
                        D_0[i*grids+j] = ae + an + aw + as + ( fe - fw + fn - fs);
                        B_source[i*grids+j] =  0.5 * 4.0 * (x + y) * delta_x * delta_y;
                    }
        }
    }

}

void vector_assemble(double** phi, const vector<double>& D_0, 
                    const vector<double>& D_p1, const vector<double>& D_p2, 
                    const vector<double>& D_n1, const vector<double>& D_n2, 
                    int grids, int n1) {
                        int k=0, l=0, m=0, n=0, o=0;

                        for (int i = 0; i < n1; ++i){
                            for (int j = 0; j < n1; ++j) {
                                if ( i == j ) {
                                    phi[i][j] = D_0[k];
                                    k++;
                                }
                                else if ( j == i + 1){
                                    phi[i][j] = D_p1[l];
                                    l++;
                                }
                                else if ( j == i - 1){
                                    phi[i][j] = D_n1[m+1];
                                    m++;
                                }
                                else if ( j == i + grids){
                                    phi[i][j] = D_p2[n];
                                    n++;
                                }
                                else if ( j == i - grids){
                                    phi[i][j] = D_n2[o+grids];
                                    o++;
                                }
                                else
                                    phi[i][j] = 0.0;

                            }
                        }
}

void gauss_seidel(double** phi, const std::vector<double>& B_source, int n1, vector<double>& x_result) {

    int max_iter = 10000, iter;
    double tolerance = 1e-6, error = 0.0;
    for (iter = 0; iter < max_iter; ++iter) {
        std::vector<double> x_old = x_result;

        for (int i = 0; i < n1; ++i) {
            double sum = 0.0;
            for (int j = 0; j < n1; ++j) {
                if (j != i)
                    sum += phi[i][j] * x_result[j];
            }
            x_result[i] = (B_source[i] - sum) / phi[i][i];
        }

        error = 0.0;
        for (int i = 0; i < n1; ++i)
            error += std::abs(x_result[i] - x_old[i]);

        if (error < tolerance) {
            break;
        }
    }
    cout << "error is "<<error <<" at iteration "<<iter<< endl;
}

void result_print(vector<double>& x_result, int n1) {   // vector<double>& x_result
    for (int i = 0; i < n1; ++i) {
        //for (int j = 0; j < n1; ++j) {
            cout << setw(10) << fixed << setprecision(3) << x_result[i] << " ";
        //}
        cout << endl;
    }
}

int main() {
    int grids, n1;
    cout << "Enter the grid \nFor example \n10 for For 10 x 10 \n20 for 20 x 20 \n";
    cin >> grids;
    n1 = grids * grids;

    double** phi = new double*[n1];
    for (int i = 0; i < n1; i++) 
        phi[i] = new double[n1];
    for ( int i =0; i < n1; ++i)
        for(int j =0; j < n1; ++j)
            phi[i][j] = 0.0;

    vector<double> D_0(n1, 0.0);
    vector<double> D_p1(n1, 0.0);
    vector<double> D_p2(n1, 0.0);
    vector<double> D_n1(n1, 0.0);
    vector<double> D_n2(n1, 0.0);
    vector<double> B_source(n1, 0.0);
    vector<double> x_result(n1, 0.0);

    for ( int i =0; i < n1; ++i) {
        D_0[i] = 0.0;
        D_p1[i] = 0.0;
        D_p2[i] = 0.0;
        D_n1[i] = 0.0;
        D_n2[i] = 0.0;
    }

    vector_assign(D_0, D_p1, D_p2, D_n1, D_n2, grids, n1, B_source);
    vector_assemble(phi, D_0, D_p1, D_p2, D_n1, D_n2, grids, n1);
    gauss_seidel(phi, B_source, n1, x_result);
    result_print(x_result, n1);

    for (int i = 0; i < n1; i++) 
        delete[] phi[i];
    return 0;
}

    








