#include <stdio.h>
#include <stdlib.h>
#include <math.h>


// ---- Funcions per a executar els algorismes ----
double* gauss_seidel_tridiagonal(int n, double*L, double*D, double* U, double* b, double* x0, int max_iterations, double tolerance)
{
    double* x_old = (double*)malloc(n * sizeof(double));
    double* x_new = (double*)malloc(n * sizeof(double));
    double norm;
    for(int i = 0; i< n ; i++){
        x_old[i] = x0[i];

    }

    for(int iter = 0; iter < max_iterations; iter++){

        for(int i = 0; i < n; i++){

            if(i == 0){
                x_new[0] = (b[0] - U[0] * x_old[1]) / D[0];
            }
            else if(i == n - 1){
                x_new[n - 1] = (b[n - 1] - L[n - 1] * x_new[n - 2]) / D[n - 1];
            }
            else{
                x_new[i] = (b[i] - L[i] * x_new[i - 1] - U[i] * x_old[i + 1]) / D[i];
            }
        }
        norm = 0.0;
        for(int i = 0; i < n; i++){
            norm += (x_new[i] - x_old[i]) * (x_new[i]- x_old[i]);
        }
        norm = sqrt(norm);
                    
        if(norm < tolerance){
            printf("Convergit en %d iteracions.\n", iter + 1);
            break;
        }

        for(int i = 0; i < n; i++){
            x_old[i] = x_new[i];
        }
    }
    
    printf("Norma = %f\n", norm);
    free(x_old);
    return x_new;

}

double* jacobi_tridiagonal(int n, double* L, double* D, double* U, double* b, double* x0, int max_iterations, double tolerance){

    double* x_old = (double*) malloc(n * sizeof(double)); // Reserva memòria per a la iteració actual
    double* x_new = (double*) malloc(n * sizeof(double)); // Reserva memòria per a la nova iteració


    // Inicialitzem x_old amb x0
    for(int i = 0; i < n; i++){
        x_old[i] = x0[i];
    }
    
    double norm; 
    for (int iter = 0; iter < max_iterations; iter++){

        // Calculem cada element de x_new. 
        // ATENCIÓ. ELS INDEX COMENCEN A 0.
        // Per cada fila, només fem 3 operacions degut a la tridiagonalitat
        for (int i = 0; i < n; i++){ 
            double sum = 0.0;

            if(i > 0){
                sum += L[i] * x_old[i - 1];
            }
            if(i < n - 1){
                sum += U[i] * x_old[i + 1];
            }

            x_new[i] = (b[i] - sum) / D[i];
        }

        // Comprovem la convergència
        norm = 0.0;
        for(int i = 0; i < n; i++){
            norm += (x_new[i] - x_old[i]) * (x_new[i] - x_old[i]);
        }
        norm = sqrt(norm);
        

        if(norm < tolerance){

            printf("Convergit en %d iteracions.\n", iter + 1);
            break;
        }

        // Actualitzem x_old per a la següent iteració
        for(int i = 0; i < n; i++){
            x_old[i] = x_new[i];
        }

    }

    printf("Norma = %f\n", norm);

    free(x_old);
    return x_new;
}

double* sor_triangular(int n, double* L, double* D, double* U, double* b, double* x0,  double omega, int max_iterations, double tolerance){
    double* x_old = (double*)malloc(n * sizeof(double));
    double* x_new = (double*)malloc(n * sizeof(double));
    double norm;
    for(int i = 0; i< n ; i++){
        x_old[i] = x0[i];
    }

    for(int iter = 0; iter < max_iterations; iter++){

        for(int i = 0; i < n; i++){

            if(i == 0){
                x_new[i] = x_old[i] + omega/D[i]*(b[i]-D[i]*x_old[i] - U[i]*x_old[i+1]);
            }
            else if(i == n-1){
                x_new[i] = x_old[i] + omega/D[i]*(b[i]-L[i]*x_new[i-1] - D[i]*x_old[i]);
            }
            else{
                x_new[i] = x_old[i] + omega/D[i]*(b[i]-L[i]*x_new[i-1]-D[i]*x_old[i]-U[i]*x_old[i+1]);
            }
        } 
        norm = 0.0;
        for(int i = 0; i < n; i++){
            norm += (x_new[i] - x_old[i]) * (x_new[i]- x_old[i]);
        }
        norm = sqrt(norm);
                    
        if(norm < tolerance){
            printf("Convergit en %d iteracions.\n", iter + 1);
            break;
        }

        for(int i = 0; i < n; i++){
            x_old[i] = x_new[i];
        }
    }

    printf("Norma = %f\n", norm);
    free(x_old);
    return x_new;
}

double optimum_sor_factor(int n, double* L, double* D, double* U){
    // Si la matriu és real, simetrica, definida positiva i tridiagonal,
    // el factor òptim de relaxació ω es pot aproximar com:
    // ω_opt = 2 / (1 + sqrt(1 - ρ(GS)))
    // On ρ(GS) és el radi espectral del mètode de Gauss-Seidel associat.
    
    // Calculem UNA APROXIMACIÓ del radi espectral utilitzant el teorema de Gerschgorin
    double rho_gs = 0.0;
    double center, radius;
    
    // Per cada fila, calculem el centre i el radi del disc de Gerschgorin
    for(int i = 0; i < n; i++) {
        center = fabs(D[i]); // El centre és l'element diagonal
        radius = 0.0;
        
        // Sumem els elements no diagonals de la fila
        if(i > 0) radius += fabs(L[i]);     // Element sota la diagonal
        if(i < n-1) radius += fabs(U[i]);   // Element sobre la diagonal
        
        // El radi espectral serà el màxim dels valors |centre| + radi
        double disc_value = center + radius;
        if(disc_value > rho_gs) {
            rho_gs = disc_value;
        }
    }
    
    // Normalitzem el radi espectral dividint per la norma de la diagonal
    double diagonal_norm = 0.0;
    for(int i = 0; i < n; i++) {
        diagonal_norm = fmax(diagonal_norm, fabs(D[i]));
    }
    
    rho_gs = rho_gs / diagonal_norm;
    if(rho_gs >= 1.0) rho_gs = 0.99; // Assegurem convergència

    return 2.0 / (1.0 + sqrt(1.0 - rho_gs));
}

// ---- Paràmetres globals ----
int N = 100;
double a, b; 
int itermax = 10000; 
double tol; 
double* y;
double* t_indep;
double* L;
double* U;
double* D;

// ---- Funcions del problema ----
double f(double x) { return sin(x); }
double p(double x) { return 1.0; }
double q(double x) { return 0.0; }
double r(double x) { return 1.0; }

// ---- Inicialització ----
void setup() {
    a = 0.0; 
    b = 1.0; 
    tol = 1e-6; 

    y = (double*)malloc(N * sizeof(double));
    t_indep = (double*)malloc(N * sizeof(double));
    L = (double*)malloc(N * sizeof(double));
    U = (double*)malloc(N * sizeof(double));
    D = (double*)malloc(N * sizeof(double));

    if (!y || !t_indep || !L || !U || !D) {
        fprintf(stderr, "Error: no s'ha pogut allotjar memòria.\n");
        exit(1);
    }

    double h = 1.0 / (N + 1);
    double h_squared = h * h;
    double two_h = 2.0 * h;
    double x;

    // Interior del domini
    for (int i = 1; i < N - 1; i++) {
        x = i * h;
        t_indep[i] = f(x);
        D[i] = r(x) - 2 * p(x) / h_squared;
        U[i] = p(x) / h_squared + q(x) / (two_h);
        L[i] = p(x) / h_squared - q(x) / (two_h);
        y[i] = 0.0;
    }

    // Extrems
    D[0] = r(h) - 2 * p(h) / h_squared;
    U[0] = p(h) / h_squared + q(h) / (two_h);
    L[0] = 0.0;

    D[N - 1] = r(1.0) - 2 * p(1.0) / h_squared;
    L[N - 1] = p(1.0) / h_squared - q(1.0) / (two_h);
    U[N - 1] = 0.0;

    // Condicions de frontera
    t_indep[0] = f(h) - (p(h) / h_squared - q(h) / (two_h)) * a;
    t_indep[N - 1] = f(1.0) - (p(1.0) / h_squared - q(1.0) / (two_h)) * b;
   
}

// ---- Programa principal ----
int main() {
    setup();

    printf("\nEscull el mètode iteratiu:\n");
    printf("1. Jacobi\n");
    printf("2. Gauss-Seidel\n");
    printf("3. SOR\n");
    printf("Opció: ");

    int opcio;
    if (scanf("%d", &opcio) != 1) {
        fprintf(stderr, "Error: entrada no vàlida.\n");
        return 1;
    }

    if (opcio == 1) {
        printf("\nExecutant mètode de Jacobi...\n");
        y = jacobi_tridiagonal(N, L, D, U, t_indep, y, itermax, tol);
    } 
    else if (opcio == 2) {
        printf("\nExecutant mètode de Gauss-Seidel...\n");
        y = gauss_seidel_tridiagonal(N, L, D, U, t_indep, y, itermax, tol);
    } 

    else if(opcio == 3){
        double omega;

        omega = optimum_sor_factor(N, L, D, U);
        printf("Vols utilitzar una aproximació del factor de relaxació òptim (ω) = %f (s/n): ", omega);
        // Llegim la resposta amb fgets; si l'usuari només prem Enter es considera "sí"
        {
            int ch;
            while ((ch = getchar()) != '\n' && ch != EOF) ; // descarta newline pendent del scanf anterior

            char buf[64];
            if (!fgets(buf, sizeof(buf), stdin)) {
                fprintf(stderr, "Error: entrada no vàlida.\n");
                return 1;
            }
            // Si només ha premut Enter (linia buida) buf[0] == '\n' -> utilitzem omega òptim
            if (buf[0] != '\n') {
                char resp = buf[0];
                if (resp != 's' && resp != 'S') {
                    printf("Introdueix el valor de ω (0 < ω < 2): ");
                    if (!fgets(buf, sizeof(buf), stdin)) {
                        fprintf(stderr, "Error: entrada no vàlida.\n");
                        return 1;
                    }
                    char *endptr;
                    double tmp = strtod(buf, &endptr);
                    if (endptr == buf || tmp <= 0.0 || tmp >= 2.0) {
                        fprintf(stderr, "Error: valor de ω no vàlid.\n");
                        return 1;
                    }
                    omega = tmp;
                }
            }
        }
        printf("\nExecutant mètode SOR...\n");
        y = sor_triangular(N, L, D, U, t_indep, y, omega, itermax, tol);
    }


    else {
        fprintf(stderr, "Opció no vàlida.\n");
        return 1;
    }

    // Guardem les dades per graficar
    FILE* fout = fopen("solution.dat", "w");
    if (fout == NULL) {
        perror("Error obrint fitxer");
        return 1;
    }

    double h = 1.0 / (N + 1);
    for (int i = 0; i < N; i++) {
        double x = (i + 1) * h;
        fprintf(fout, "%.8f %.8f\n", x, y[i]);
    }
    fclose(fout);

    printf("\nResultats guardats a 'solution.dat'.\n");    

    // Alliberem memòria
    free(y);
    free(t_indep);
    free(L);
    free(U);
    free(D);
    return 0;
}