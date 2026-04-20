#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* * 1. Fixar els paràmetres del mètode
 * Valors extrets de l'enunciat de la pràctica.
 */ 

#define N 2000    // Nombre de punts de la corba que es vol calcular
#define IMAX 15   // Nombre màxim d'iteracions en el mètode de Newton
#define H 0.01    // Distància entre els punts (pas h)
#define PREC 1e-8 // Precisió del mètode de Newton
#define TOL 1e-10 // Control de divisions entre zero (tolerància)

/* Funció f(x,y) que defineix la corba implícita f(x,y) = 0 */
double f(double x, double y) {
  return 2 * pow(x, 4) + 3 * pow(x, 2) - 4 * x + pow(y, 2) - 7 * y +
         pow(x, 3) * y + exp(x + y) - x * sin(y) - 8;
}

/* Derivada parcial de f respecte a x */
double dfdx(double x, double y) {
  return 8 * pow(x, 3) + 6 * x - 4 + 3 * pow(x, 2) * y + exp(x + y) - sin(y);
}

/* Derivada parcial de f respecte a y */
double dfdy(double x, double y) {
  return 2 * y - 7 + pow(x, 3) + exp(x + y) - x * cos(y);
}

/* 3. Funció per trobar el punt inicial (x0, y0) tallant amb l'eix Y=0 */
int trobar_punt_inicial(double *x, double *y) {
  double x_k, f_val, df_val;
  int iter;

  /* Inicialització: Fixem y=0 i fem una estimació inicial per x */
  *y = 0.0;
  *x = 1.5; // Estimació inicial (podem provar 1.5 o -0.5 que sabem que hi ha
            // arrel)

  printf("Buscant punt inicial a l'eix Y=0 amb Newton...\n");
  printf("Iter  x          f(x,0)\n");
  printf("---------------------------\n");

  for (iter = 0; iter < IMAX; iter++) {
    x_k = *x;

    /* Avaluem funció i derivada en (x_k, 0) */
    f_val = f(x_k, *y);
    df_val = dfdx(x_k, *y);

    /* Comprovació de convergència (si f(x) és prou petit) */
    if (fabs(f_val) < PREC) {
      printf("Convergència assolida en %d iteracions.\n", iter);
      return 1; // Èxit
    }

    /* Evitem divisió per zero */
    if (fabs(df_val) < TOL) {
      printf("Error: Derivada propera a 0. No es pot continuar.\n");
      return 0; // Error
    }

    /* Pas de Newton 1D: x = x - f/f' */
    *x = x_k - (f_val / df_val);

    printf("%3d   %8.6f   %8.2e\n", iter, *x, f_val);
  }

  printf("Error: Mètode no convergeix després de %d iteracions.\n", IMAX);
  return 0; // No ha convergit
}

/* Calcula el vector tangent unitari (v, w) en el punt (x, y).
   v_ant, w_ant: Components del tangent en el pas anterior (per controlar el
   sentit). Si és el primer pas, passar v_ant=0, w_ant=0.
*/
void calcular_tangent(double x, double y, double v_ant, double w_ant, double *v,
                      double *w) {
  double fx, fy, norma, prod_escalar;

  // 1. Calculem el gradient (vector normal a la corba)
  fx = dfdx(x, y);
  fy = dfdy(x, y);

  // 2. Obtenim un vector tangent (ortogonal al gradient)
  // Matemàticament, si n = (A, B), un vector perpendicular és (-B, A)
  *v = -fy;
  *w = fx;

  // 3. Normalitzem el vector perquè tingui mòdul 1
  norma = sqrt(pow(*v, 2) + pow(*w, 2));

  if (norma < TOL) {
    // Això només passa si estem en un punt singular (gradient = 0)
    printf("Error: Punt singular detectat, gradient nul.\n");
    *v = 0;
    *w = 0;
    return;
  }

  *v = *v / norma;
  *w = *w / norma;

  // 4. Control d'orientació (evitar que la corba torni enrere)
  // Si no és el primer punt (v_ant i w_ant no són 0)
  if (v_ant != 0.0 || w_ant != 0.0) {
    prod_escalar = (*v) * v_ant + (*w) * w_ant;

    // Si el producte escalar és negatiu, el vector apunta al sentit contrari
    // Invertim els signes
    if (prod_escalar < 0) {
      *v = -(*v);
      *w = -(*w);
    }
  }
}

/* * Funció Correctora (Mètode de Newton per a sistemes)
 * Entrades:
 * x, y: Punteres a l'aproximació inicial (predicció). Es modificaran per donar
 * la solució. x_ant, y_ant: El punt anterior de la corba (fix). Retorn: 1 si
 * convergeix, 0 si falla.
 */
int corrector_newton(double *x, double *y, double x_ant, double y_ant) {

  /*
  Sigui
  F1 := f(x, y)
  F2 := (x-x_ant)^2 + (y-y_ant)^2 - H^2

  F = (F1, F2)

  Ara l'objectiu és resoldre el sistema no lineal

  F1 = 0
  F2 = 0

  Per a fer-ho utilitzarem el mètode de Newton. En cada iteració del mètode de
  Newton, resoldrem el sistema lineal (2x2) DF(x, y)z = -F(x, y) amb cramer

  */
  int k;
  double F1, F2;             // Valors de les funcions (residus)
  double J11, J12, J21, J22; // Elements de la matriu Jacobiana
  double det;                // Determinant del Jacobiana
  double z1, z2;             // Increments (correccions)

  for (k = 0; k < IMAX; k++) {
    // 1. Avaluem el sistema d'equacions (F)
    F1 = f(*x, *y);
    F2 = pow(*x - x_ant, 2) + pow(*y - y_ant, 2) - pow(H, 2);

    // 2. Comprovem convergència (Norma màxima o euclidiana dels residus)
    // Si les dues equacions estan a prop de 0, hem acabat.
    if (fabs(F1) < PREC && fabs(F2) < PREC) {
      return 1; // Convergència exitosa
    }

    // 3. Calculem la Matriu Jacobiana J a l'iterat actual
    // Fila 1: Derivades de la corba f(x,y)
    J11 = dfdx(*x, *y);
    J12 = dfdy(*x, *y);

    // Fila 2: Derivades de l'equació de la circumferència
    J21 = 2 * (*x - x_ant);
    J22 = 2 * (*y - y_ant);

    // 4. Calculem el Determinant
    det = J11 * J22 - J12 * J21;

    if (fabs(det) < TOL) {
      printf("Error: Jacobiana singular en iteració %d.\n", k);
      return 0;
    }

    // 5. Resolem el sistema lineal J * [z1, z2] = -F per iterar en el metode de
    // Newton Usant Cramer: z1 = det(Mx) / det, z2 = det(My) / det Nota: El
    // costat dret és -F1 i -F2
    z1 = ((-F1) * J22 - (-F2) * J12) / det;
    z2 = (J11 * (-F2) - (-F1) * J21) / det;

    // 6. Actualitzem l'aproximació (mètode de Newton)
    *x = *x + z1;
    *y = *y + z2;
  }

  printf("Avís: El corrector no ha convergit després de %d iteracions.\n",
         IMAX);
  return 0;
}

int main() {
  FILE *fitxer;
  double x0, y0;         // Punt inicial absolut (arrel a l'eix)
  double x, y;           // Punt actual
  double x_pred, y_pred; // Punt predit
  double v, w;           // Vector tangent actual
  double v_ant, w_ant;   // Vector tangent del pas anterior
  int i, sentit;
  double dist_origen;

  /* 1. Obrim el fitxer per guardar resultats (format per gnuplot) */
  fitxer = fopen("resultats.dat", "w");
  if (fitxer == NULL) {
    printf("Error obrint el fitxer.\n");
    return 1;
  }

  /* 2. Busquem el punt inicial (x0, y0) */
  if (!trobar_punt_inicial(&x0, &y0)) {
    printf("No s'ha pogut trobar el punt inicial.\n");
    fclose(fitxer);
    return 1;
  }

  printf("Punt inicial trobat: (%f, %f)\n", x0, y0);
  fprintf(fitxer, "%f %f\n", x0, y0); // Guardem el primer punt

  /* -----------------------------------------------------
     Bucle principal: Fem dues passades (sentit = 1 i sentit = 2)
     Sentit 1: Avancem en la direcció natural del tangent.
     Sentit 2: Forcem la direcció contrària inicialment.
     ----------------------------------------------------- */

  for (sentit = 1; sentit <= 2; sentit++) {

    printf("\nIniciant recorregut en sentit %d...\n", sentit);

    // Reiniciem variables al punt inicial
    x = x0;
    y = y0;

    // Per al primer pas de cada sentit, necessitem inicialitzar v_ant, w_ant
    if (sentit == 1) {
      // Sentit normal: No tenim històric, passem 0
      v_ant = 0.0;
      w_ant = 0.0;
    } else {
      // Sentit contrari: Calculem la tangent a l'origen i la INVERTIM
      calcular_tangent(x0, y0, 0.0, 0.0, &v, &w);
      v_ant = -v;
      w_ant = -w;
      // Això forçarà que el proper 'calcular_tangent' segueixi aquesta direcció
      // invertida
    }

    /* Bucle de continuació per a N punts */
    for (i = 0; i < N; i++) {

      // a) Calculem vector tangent (v,w)
      // La funció interna ja s'encarrega de mantenir el sentit respecte v_ant
      calcular_tangent(x, y, v_ant, w_ant, &v, &w);

      // b) Predicció: Saltem distància H en direcció tangent
      x_pred = x + H * v;
      y_pred = y + H * w;

      // c) Correcció: Aterrem de nou a la corba
      // Nota: Passem x i y (valors actuals) com a 'punts anteriors' de
      // referència
      if (!corrector_newton(&x_pred, &y_pred, x, y)) {
        printf("El corrector ha fallat al pas %d. Aturant aquest sentit.\n", i);
        break;
      }

      // Actualitzem el punt actual amb el nou punt corregit
      x = x_pred;
      y = y_pred;

      // Guardem al fitxer
      fprintf(fitxer, "%f %f\n", x, y);

      // Actualitzem els tangents "anteriors" per a la següent iteració
      v_ant = v;
      w_ant = w;

      // CONDICIÓ DE PARADA: Tancament del bucle
      // Si estem lluny de l'inici (i > 10) i tornem a estar a prop de (x0, y0)
      dist_origen = sqrt(pow(x - x0, 2) + pow(y - y0, 2));

      if (i > 10 && dist_origen < H) {
        printf("Corba tancada detectada al pas %d. Aturant.\n", i);
        break;
      }
    }

    // Separem els dos sentits en el fitxer (perquè gnuplot no uneixi la línia)
    fprintf(fitxer, "\n\n");
  }

  fclose(fitxer);
  printf("Càlcul finalitzat. Resultats guardats a 'resultats.dat'.\n");
  return 0;
}
