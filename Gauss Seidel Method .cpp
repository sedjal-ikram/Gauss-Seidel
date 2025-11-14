#include <iostream>
#include <cmath>
using namespace std;

const double eps = 1e-10;   // Convergence tolerance (very small number)
const int max_itr = 100;   // Maximum number of iterations

// Function to read the system
void readsystem(int &N, double A[50][50], double B[50]) {
    cout << "Enter the number of equations: ";
    cin >> N;

    cout << "Enter the coefficients of matrix A:\n";
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
            cin >> A[i][j];

    cout << "Enter the constants of vector B:\n";
    for (int i = 0; i < N; i++)
        cin >> B[i];
}

// Checks if the matrix is diagonally dominant
bool isDiagonallyDominant(int N, double A[50][50]) {
    for (int i = 0; i < N; i++) {
        double sum = 0.0;
        for (int j = 0; j < N; j++) {
            if (i != j)
                sum += fabs(A[i][j]);
        }
        if (fabs(A[i][i]) < sum)
            return false; // the diagonal is not dominant
    }
    return true;
}

// Méthode de Gauss–Seidel
void gaussSeidel(int N, double A[50][50], double B[50], double X[50]) {
    double x_old[50];
    int iter = 0;
    bool converged;

    // Initialize X to 0
    for (int i = 0; i < N; i++)
        X[i] = 0.0;

    // Check for diagonal dominance
    if (!isDiagonallyDominant(N, A))
        cout << "\n The matrix is not diagonally dominant. Convergence is not guaranteed.\n";

    cout << "\nStarting Gauss-Seidel iterations...\n";

    do {
        converged = true;

        // saved the old values
        for (int i = 0; i < N; i++)
            x_old[i] = X[i];

        // Main loop (row by row)
        for (int i = 0; i < N; i++) {
            double sum1 = 0.0; // sum of the lower terms (j < i)
            double sum2 = 0.0; // sum of the upper terms (j > i)

            for (int j = 0; j < i; j++)
                sum1 += A[i][j] * X[j];       // values that have already been updated

            for (int j = i + 1; j < N; j++)
                sum2 += A[i][j] * x_old[j];   // Old values

            //  Gauss–Seidel Method
            X[i] = (B[i] - sum1 - sum2) / A[i][i];
        }

        // Check for convergence
        for (int i = 0; i < N; i++) {
            if (fabs(X[i] - x_old[i]) > eps) {
                converged = false;
                break;
            }
        }

        iter++;
        cout << "Iteration " << iter << ": ";
        for (int i = 0; i < N; i++)
            cout << X[i] << " ";
        cout << endl;

    } while (!converged && iter < max_itr);

    cout << "\nMethod finished after " << iter << " iterations.\n";
    if (converged)
        cout << "Convergence achieved.\n";
    else
        cout << "Maximum iterations reached without full convergence.\n";
}

// Display the final results
void displaySolution(int N, double X[50]) {
    cout << "\nApproximate solution:\n";
    for (int i = 0; i < N; i++)
        cout << "x[" << i + 1 << "] = " << X[i] << endl;
}

int main() {
    int N;
    double A[50][50], B[50], X[50];
 // Call the functions
    readsystem(N, A, B);
    gaussSeidel(N, A, B, X);
    displaySolution(N, X);

    return 0;
}
