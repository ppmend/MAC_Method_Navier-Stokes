//-----------------------------------------------------------------------------
/*
   Universidade Federal de Uberlândia
   Faculdade de Engenharia Química

Data: 07/03/2026
Autor: Pedro Paulo Nogueira Mendonça

Resolve as Eqs. de Navier-Stokes e a Eq. do Calor 2D com a hipótese
de Boussinesq via método da Projeção em uma malha deslocada com um
esquema de diferenças finitas em um domínio [0,Lx] x [0, Ly].

Resolve a Equação de Poisson para a correção da Pressão
via Método de Gauss-Seidel e SOR.
*/
//-----------------------------------------------------------------------------
// Bibliotecas do sistema

#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<string.h>

//-----------------------------------------------------------------------------

typedef struct {
  int *type;
  double *u;
  double *v;
  double *psi; // Correção da pressão
  double *p;
  double *T;
} StateField;

typedef struct {
  int cycle;
  int Nx;
  int Ny;
  int Nt;
  double Lx;
  double Ly;
  double dx;
  double dy;
  double t;
  double dt;
  double t_final;
  double gx;
  double gy;
  double density;
  double viscosity;
  double condutivity;
  double Cp;
  double u0;
  double T0;
  double Beta;
  double Ra;
  double Pr;
  double Re;
  int ItTotal;
} params_t;

params_t *params; // Informação global

//-----------------------------------------------------------------------------
// Macros

#define PI acos(-1.0)

#define CELL_INVALID 0
#define CELL_FLUID 1
#define CELL_NOSLIP 2
#define CELL_FREESLIP 4
#define CELL_OUTFLOW 8
#define CELL_INFLOW 16

#define cell(i, j)   ((j) *  params->Nx    + (i))
#define cell_u(i, j) ((j) * (params->Nx+1) + (i))
#define cell_v(i, j) ((j) *  params->Nx    + (i))

#define ITMAX 500000
#define TOL 1e-8

//-----------------------------------------------------------------------------

// Declaração de funções

StateField *SetDomain();
void Solver(StateField *field);
void SolveHeat(StateField *field, StateField *field_old);
void SolveNavierStokes(StateField *field, StateField *field_old);
void SolvePressao(StateField *field);
void SolveVelocidadeContinua(StateField *field);
void SetBoundary(StateField *field_old);
void write_vtk(StateField *field, int frame);
void print_type(int *type);
void print_p(double *p);
void print_T(double *T);
void print_u(double *u);
void GetStability(StateField *field);
StateField *sf_alloc();
void freeField(StateField *field);
StateField *fieldCopy(StateField *field);

//-----------------------------------------------------------------------------

int main() {

  params = calloc(1, sizeof(params_t)); // Paprâmetros globais

  // Declaração das variáveis
  StateField *field;

  field = SetDomain();

  GetStability(field);

  Solver(field);

  print_type(field->type);
  print_u(field->u);

  printf("\nNumero total de iteracoes: %d", params->ItTotal);
  printf("\nRa = %f", params->Ra);
  printf("\nPr = %f\n\n", params->Pr);

  freeField(field);
  free(params);

  return 1;

}

//-----------------------------------------------------------------------------

StateField *SetDomain() { // Definindo domínio inicial

  StateField *field;

  // Lid-driven cavity
  params->Nx = 50;
  params->Ny = 240;
  params->Nt = 10000;
  params->Lx = 3; // Comprimento do sistema [m]
  params->Ly = 1;
  params->t_final = 2.; // Tempo final [s]

  params->density = 1.; // [kg/m^3]
  params->viscosity = 1.e-2; // [Pa.s]

  field = sf_alloc();

  params->ItTotal = 0;

  double x,y; // Coordenada dos pontos

  params->dx = params->Lx / params->Nx;
  params->dy = params->Ly / params->Ny;

  params->dt = params->t_final/params->Nt;

  double T1 = 0.;  // ºC
  double T2 = 0.; // ºC

  params->condutivity = 1.e-2;
  params->Cp = 1.;
  params->T0 = 20.;
  params->Beta = 0.;
  params->gy = 0.;
  params->gx = 0.;

  double alpha =  params->condutivity / ( params->density * params->Cp );
  double kvisco = params->viscosity / params->density;

  params->Ra = params->gy * params->Beta * pow(params->Lx, 3) * fabs(T2-T1) / ( kvisco * alpha );
  params->Pr = kvisco / alpha;
  params->Re = 1.0 * params->Ly / kvisco;

  // Set cells
  for(int j = 0 ; j < params->Ny ; j++){
	for(int i = 0 ; i < params->Nx ; i++){
      x = params->dx*i;
      y = params->dy*j;

      if ( i == params->Nx-1 ){
          field->type[cell(i,j)] = CELL_OUTFLOW;
      } else if ( i == 0 ){
          field->type[cell(i,j)] = CELL_INFLOW;
      } else if ( j == 0 || j == params->Ny-1 ){
          field->type[cell(i,j)] = CELL_FREESLIP;
      } // else if ( i == params->Nx-1 ){
        //  field->type[cell(i,j)] = CELL_OUTFLOW;
      else{
		  field->type[cell(i,j)] = CELL_FLUID;
		  //int mid = params->Ny / 2;
          //if(j < mid) field->u[cell_u(i+1,j)]   = 1.0;
          //else field->u[cell_u(i+1,j)]   = 1.5;
	  }



	}
  }

  printf("Ny = %i\n", params->Ny);
  printf("Nx = %i\n", params->Nx);

  return field;
}

//-----------------------------------------------------------------------------

void Solver(StateField *field){

  int n_print = 0;

  StateField *field_old;

  for ( int cycle = 0 ; cycle <= params->Nt ; cycle++ ) {
	params->t = cycle * params->dt;

	SetBoundary(field);

	field_old = fieldCopy(field); // representa o tempo anterior (n <- n+1)

	// ------------ RESOLVE A DISTRIBUIÇÃO DE TEMPERATURAS ------------

        //SolveHeat(field, field_old);
        //SetBoundary(field);

	// ------------ RESOLVE A VELOCIDADE NÃO CONTÍNUA DE NAVIER STOKES-BOUSSINESQ ------------

        SolveNavierStokes(field, field_old); // Utiliza da pressão no tempo (n)
        SetBoundary(field);

	// ------------ EQUAÇÃO DE POISSON PARA A PRESSÃO ------------

        SolvePressao(field); // Corrige a pressão para o tempo (n+1)

	// ------------ CORRIGINDO A VELOCIDADE ------------

        SolveVelocidadeContinua(field); // Corrige a velocidade com a pressão no tempo (n+1)
        //SetBoundary(field);

    //write_vtk(field, cycle); // Salva os campos de velocidade e pressão.
    if ( cycle % 20 == 0 ) {
	  printf("\nSave OUTPUT: %i", n_print);

		write_vtk(field, n_print++); // Salva os campos de velocidade e pressão.
	}

	freeField(field_old);

	memset(field->psi, 0, params->Nx*params->Ny*sizeof(double)); // Reinicializa psi para o próximo passo

	double mass_in = 0.0, mass_out = 0.0;

    for (int j = 1; j < params->Ny-1; j++) {
        mass_in  += field->u[cell_u(1,j)] * params->dy;
        mass_out += field->u[cell_u(params->Nx-1,j)] * params->dy;
    }

    printf("\n\nMass in  = %.8f\n", mass_in);
    printf("Mass out = %.8f\n", mass_out);
    printf("Erro     = %.8f\n", mass_in - mass_out);

    }

}

//-----------------------------------------------------------------------------

void SolveNavierStokes(StateField *field, StateField *field_old){

  double x, y;

  double ue, ve; // sinal do escoamento
  double Pe; // número de Peclet
  double kvisco = params->viscosity / params->density;

  double udir, uesq, fu; // parâmetros para cálculo de d(u^2)/dx
  double unor, usul, fuv; // parâmetros para cálculo de d(uv)/dy
  double u2x, u2y; // termos viscosos

  double vdir, vesq, fv; // parâmetros para cálculo de d(v^2)/dx
  double vnor, vsul, fvu; // parâmetros para cálculo de d(vu)/dy
  double v2x, v2y; // termos viscosos

    for( int i = 1 ; i < params->Nx-1 ; i++ ){
	  //x = (double) i * params->dx;
	  for( int j = 1 ; j < params->Ny-1 ; j++ ){
		//y = (double) j * params->dy;

		if ( field->type[cell(i,j)] & CELL_FLUID ) {

		  // Eq. da cons. da quant. de movimento na direção x
		  if ( field->type[cell(i+1,j)] & CELL_FLUID || field->type[cell(i+1,j)] & CELL_OUTFLOW ) {

			// ------------ Cálculo de d(u2)/dx ------------

			// Calcula (uu)_{i+1} = "udir"
			ue = 0.5 * (field_old->u[cell_u(i+2,j)] + field_old->u[cell_u(i+1,j)]);
			Pe = fabs(ue) * params->dx / kvisco;

			if(Pe < 2.0) udir = ue * ue;
			else if(ue >= 0.0) udir = ue * field_old->u[cell_u(i+1,j)];
			else udir = ue * field_old->u[cell_u(i+2,j)];

			// Calcula (uu)_i = "uesq"
			ue = 0.5 * (field_old->u[cell_u(i+1,j)] + field_old->u[cell_u(i,j)]);
			Pe = fabs(ue) * params->dx / kvisco;

			if(Pe < 2.0) uesq = ue * ue;
			else if(ue >= 0.0) uesq = ue * field_old->u[cell_u(i,j)];
			else uesq = ue * field_old->u[cell_u(i+1,j)];

			// Calcula ((uu)_{i+1} - (uu)_i)/dx = "fu"
			fu = (udir - uesq) / params->dx;


			// ------------ Cálculo de d(uv)/dy ------------

			// Calcula (uv)_{j+1} = "unor"
			ve = 0.5 * (field_old->v[cell_v(i+1,j+1)] + field_old->v[cell_v(i,j+1)]);
			Pe = fabs(ve) * params->dy / kvisco;

			if(Pe < 2.0) unor = ve * 0.5 *(field_old->u[cell_u(i+1,j)] + field_old->u[cell_u(i+1,j+1)]);
			else if(ve >= 0.0) unor = ve * field_old->u[cell_u(i+1,j)];
			else unor = ve * field_old->u[cell_u(i+1,j+1)];

			// Calcula (uv)_j = "usul"
			ve = 0.5 * (field_old->v[cell_v(i,j)] + field_old->v[cell_v(i+1,j)]);
			Pe = fabs(ve) * params->dy / kvisco;

			if(Pe < 2.0) usul = ve * 0.5 *(field_old->u[cell_u(i+1,j-1)] + field_old->u[cell_u(i+1,j)]);
			else if(ve >= 0.0) usul = ve * field_old->u[cell_u(i+1,j-1)];
			else usul = ve * field_old->u[cell_u(i+1,j)];

			// Calcula ((uv)_{j+1} - (uv)_j)/dx = "fuv"
			fuv = (unor - usul) / params->dy;

			// ------------ Cálculo dos termos viscosos ------------
			// Perceba que todos os termos estão no tempo anterior (n)

			u2x = (field_old->u[cell_u(i+2,j)] - 2.0 * field_old->u[cell_u(i+1,j)] + field_old->u[cell_u(i,j)]) / (params->dx * params->dx);
			u2y = (field_old->u[cell_u(i+1,j+1)] - 2.0 * field_old->u[cell_u(i+1,j)] + field_old->u[cell_u(i+1,j-1)]) / (params->dy * params->dy);

			// ------------ Cálculo da velocidade não continua ------------

			field->u[cell_u(i+1,j)] = field_old->u[cell_u(i+1,j)] - params->dt * (fu + fuv - kvisco * (u2x + u2y))
			- params->dt / params->density * (field_old->p[cell(i+1,j)] - field_old->p[cell(i,j)]) / params->dx + params->dt * params->gx * ( - 1.0 + params->Beta * ( (field->T[cell(i+1,j)]+field->T[cell(i,j)])/2. - params->T0 ));;

		  } // Fim do if(field->type[cell(i+1,j)] & fluid )


		  // Eq. da cons. da quant. de movimento na direção y
		  if ( field->type[cell(i,j+1)] & CELL_FLUID || field->type[cell(i,j+1)] & CELL_OUTFLOW ) {

			// ------------ Cálculo de d(v2)/dy ------------

			// Calcula (vv)_{j+1} = "vnor"
			ve = 0.5 * (field_old->v[cell_v(i,j+2)] + field_old->v[cell_v(i,j+1)]);
			Pe = fabs(ve) * params->dy / kvisco;

			if(Pe < 2.0) vnor = ve * ve;
			else if(ve >= 0.0) vnor = ve * field_old->v[cell_v(i,j+1)];
			else vnor = ve * field_old->v[cell_v(i,j+2)];

			// Calcula (vv)_j = "vsul"
			ve = 0.5 * (field_old->v[cell_v(i,j+1)] + field_old->v[cell_v(i,j)]);
			Pe = fabs(ve) * params->dy / kvisco;

			if(Pe < 2.0) vsul = ve * ve;
			else if(ve >= 0.0) vsul = ve * field_old->v[cell_v(i,j)];
			else vsul = ve * field_old->v[cell_v(i,j+1)];

			// Calcula ((vv)_{j+1} - (vv)_j)/dy = "fv"
			fv = (vnor - vsul) / params->dy;


			// ------------ Cálculo de d(vu)/dx ------------

			// Calcula (vu)_{i+1} = "vesq"
			ue = 0.5 * (field_old->u[cell_u(i+1,j+1)] + field_old->u[cell_u(i+1,j)]);
			Pe = fabs(ue) * params->dx / kvisco;

			if(Pe < 2.0) vesq = ue * 0.5 *(field_old->v[cell_v(i+1,j+1)] + field_old->v[cell_v(i,j+1)]);
			else if(ue >= 0.0) vesq = ue * field_old->v[cell_v(i,j+1)];
			else vesq = ue * field_old->v[cell_v(i+1,j+1)];

			// Calcula (vu)_{i} = "vdir"
			ue = 0.5 * (field_old->u[cell_u(i,j+1)] + field_old->u[cell_u(i,j)]);
			Pe = fabs(ue) * params->dx / kvisco;

			if(Pe < 2.0) vdir = ue * 0.5 *(field_old->v[cell_v(i,j+1)] + field_old->v[cell_v(i-1,j+1)]);
			else if(ue >= 0.0) vdir = ue * field_old->v[cell_v(i-1,j+1)];
			else vdir = ue * field_old->v[cell_v(i,j+1)];

			// Calcula ((vu)_{i+1} - (vu)_i)/dx = "fvu"
			fvu = (vesq - vdir) / params->dx;

			// ------------ Cálculo dos termos viscosos ------------
			// Perceba que todos os termos estão no tempo anterior (n)

			v2x = (field_old->v[cell_v(i+1,j+1)] - 2.0 * field_old->v[cell_v(i,j+1)] + field_old->v[cell_v(i-1,j+1)]) / (params->dx * params->dx);
			v2y = (field_old->v[cell_v(i,j+2)] - 2.0 * field_old->v[cell_v(i,j+1)] + field_old->v[cell_v(i,j)]) / (params->dy * params->dy);

			// ------------ Cálculo da velocidade não continua ------------

			field->v[cell_v(i,j+1)] = field_old->v[cell_v(i,j+1)] - params->dt * (fv + fvu - kvisco * (v2x + v2y))
			- params->dt / params->density * (field_old->p[cell(i,j+1)] - field_old->p[cell(i,j)]) / params->dy + params->dt * params->gy * ( - 1.0 +  params->Beta * ( (field->T[cell(i,j+1)]+field->T[cell(i,j)])/2. - params->T0 ));

		  } // Fim do if(field->type[cell(i,j+1)] & fluid )


		} // Fim do if(field->type[cell(i,j)] & fluid )
	  }
	}
}

//-----------------------------------------------------------------------------

void SolveHeat(StateField *field, StateField *field_old){

  double x, y;

  double ue, ve; // sinal do escoamento
  double alpha = params->condutivity / ( params->density * params->Cp );

  double uTdir, uTesq, fuT; // parâmetros para cálculo de d(u^2)/dx
  double vTnor, vTsul, fvT; // parâmetros para cálculo de d(uv)/dy
  double T2x, T2y; // termos viscosos

  double errorIt;

  double T_new;
  double omega = 1.4;
  double T_old;
  double T_sor;

  for( int It = 0; It < ITMAX ; It++ ){
    errorIt = 0.;

    for( int i = 0 ; i < params->Nx ; i++ ){
	  //x = (double) i * params->dx;
	  for( int j = 0 ; j < params->Ny ; j++ ){
		//y = (double) j * params->dy;

		if ( field->type[cell(i,j)] & CELL_FLUID ) {

            field_old->T[cell(i,params->Ny-1)] = field_old->T[cell(i,params->Ny-2)]; // Parede superior adiabática
            field_old->T[cell(i,0)] = field_old->T[cell(i,1)]; // Parede superior adiabática

			// ------------ Cálculo de d(uT)/dx ------------

			// Calcula (uT)_{i+1} = "uTdir"
			ue = field_old->u[cell_u(i+1,j)];

			if(ue > 0.) uTdir = ue * field_old->T[cell(i,j)];
			else if(ue < 0.) uTdir = ue * field_old->T[cell(i+1,j)];
			else uTdir = ue * ( field_old->T[cell(i,j)] + field_old->T[cell(i+1,j)] ) / 2.;

			// Calcula (uT)_i = "uesq"
			ue = field_old->u[cell_u(i,j)];

			if(ue > 0.) uTesq = ue * field_old->T[cell(i-1,j)];
			else if(ue < 0.) uTesq = ue * field_old->T[cell(i,j)];
			else uTesq = ue * ( field_old->T[cell(i-1,j)] + field_old->T[cell(i,j)] ) / 2.;

			// Calcula ((uT)_{i+1} - (uT)_i)/dx = "fuT"
			fuT = (uTdir - uTesq) / params->dx;


			// ------------ Cálculo de d(vT)/dy ------------

			// Calcula (vT)_{j+1} = "vTnor"
			ve = field_old->v[cell_v(i,j+1)];

			if(ve > 0.) vTnor = ve * field_old->T[cell(i,j)];
			else if(ve < 0.) vTnor = ve * field_old->T[cell(i,j+1)];
			else vTnor = ve * ( field_old->T[cell(i,j)] + field_old->T[cell(i,j+1)] ) / 2.;

			// Calcula (vT)_j = "vTsul"
			ve = field_old->v[cell_v(i,j)];

			if(ve > 0.) vTsul = ve * field_old->T[cell(i,j-1)];
			else if(ve < 0.) vTsul = ve * field_old->T[cell(i,j)];
			else vTsul = ve * ( field_old->T[cell(i,j-1)] + field_old->T[cell(i,j)] ) / 2.;

			// Calcula ((vT)_{j+1} - (vT)_j)/dx = "fvT"
			fvT = (vTnor - vTsul) / params->dy;

			// ------------ Cálculo dos termos difusivos ------------
			// Perceba que todos os termos estão no tempo anterior (n)

			T2x = (field_old->T[cell(i+1,j)] - 2.0 * field_old->T[cell(i,j)] + field_old->T[cell(i-1,j)]) / (params->dx * params->dx);
			T2y = (field_old->T[cell(i,j+1)] - 2.0 * field_old->T[cell(i,j)] + field_old->T[cell(i,j-1)]) / (params->dy * params->dy);

			// ------------ Cálculo da Temperatura no tempo (n+1) ------------

			T_new = field_old->T[cell(i,j)] - params->dt * (fuT + fvT - alpha * (T2x + T2y));

		T_old = field->T[cell(i,j)];
        T_sor = T_old + omega*(T_new - T_old); // Aplicação do SOR

        errorIt = fmax(errorIt , fabs(T_sor - T_old));

        field->T[cell(i,j)] = T_sor;

		} // Fim do if(field->type[cell(i,j)] & fluid )
	  }
	}

	if( errorIt < TOL){
		params->ItTotal = params->ItTotal + It;
		break;
	  }
  }
}

//-----------------------------------------------------------------------------

void SolvePressao(StateField *field){

  double errorIt;

  double beta = ( params->dx * params->dx ) / ( params->dy * params->dy );
  double psi_new;
  double omega = 1.95;
  double psi_old;
  double psi_sor;

    for( int It = 0; It < ITMAX ; It++ ){
	  errorIt = 0.;

      // referência (remove singularidade)
      //field->psi[cell(0,0)] = 0.0;

	  for( int i = 0 ; i < params->Nx ; i++ ){
		for( int j = 0 ; j < params->Ny ; j++ ){

		  psi_new = field->psi[cell(i,j)];

          // Algorítimo via Gauss-Seidel e SOR

		  if( field->type[cell(i,j)] & CELL_FLUID){

			// Contorno No-slip
            if(field->type[cell(i,j+1)] & (CELL_NOSLIP | CELL_INFLOW | CELL_FREESLIP))       field->psi[cell(i,j+1)] = field->psi[cell(i,j)];

            else if(field->type[cell(i,j-1)] & (CELL_NOSLIP | CELL_INFLOW | CELL_FREESLIP))  field->psi[cell(i,j-1)] = field->psi[cell(i,j)];

            if(field->type[cell(i+1,j)] & (CELL_NOSLIP | CELL_INFLOW | CELL_FREESLIP))       field->psi[cell(i+1,j)] = field->psi[cell(i,j)];

            else if(field->type[cell(i-1,j)] & (CELL_NOSLIP | CELL_INFLOW | CELL_FREESLIP))  field->psi[cell(i-1,j)] = field->psi[cell(i,j)];

            psi_new = 1.0 / (2.0 * (1.0 + beta)) * ( field->psi[cell(i+1,j)] + field->psi[cell(i-1,j)] + beta * (field->psi[cell(i,j+1)] + field->psi[cell(i,j-1)] )
                                           - params->density * params->dx * params->dx * ( (field->u[cell_u(i+1,j)] - field->u[cell_u(i,j)])/params->dx + (field->v[cell_v(i,j+1)] - field->v[cell_v(i,j)])/params->dy ) );

		    psi_old = field->psi[cell(i,j)];
            psi_sor = psi_old + omega*(psi_new - psi_old); // Aplicação do SOR

            errorIt = fmax(errorIt , fabs(psi_sor - psi_old));

            field->psi[cell(i,j)] = psi_sor;

		  }
		}
	  }

	  if( errorIt < TOL){
		printf("\nA convergencia no tempo t = %.5f foi alcancada apos %d iterações", params->t, It);
		params->ItTotal = params->ItTotal + It;
		break;
	  }
	}

	// ------------ CORRIGINDO A PRESSÃO ------------

	for( int i = 0 ; i < params->Nx ; i++ ){
	  for( int j = 0 ; j < params->Ny ; j++ ){

		if ( field->type[cell(i,j)] & CELL_FLUID ) {

		  field->p[cell(i,j)] = field->p[cell(i,j)] + field->psi[cell(i,j)] / params->dt;

		}
	  }
	}

    field->p[cell(1,1)] = 0.0;
}

//-----------------------------------------------------------------------------

void SolveVelocidadeContinua(StateField *field){

	for( int i = 0 ; i < params->Nx ; i++ ){
	  for( int j = 0 ; j < params->Ny ; j++ ){

		if(field->type[cell(i,j)] & CELL_FLUID){

          if ( field->type[cell(i+1,j)] & CELL_FLUID || field->type[cell(i+1,j)] & CELL_OUTFLOW )
            field->u[cell_u(i+1,j)] = field->u[cell_u(i+1,j)] - 1.0 / params->density * ( field->psi[cell(i+1,j)] - field->psi[cell(i,j)] ) / params->dx;

		  if ( field->type[cell(i,j+1)] & CELL_FLUID || field->type[cell(i,j+1)] & CELL_OUTFLOW)
			field->v[cell_v(i,j+1)] = field->v[cell_v(i,j+1)] - 1.0 / params->density * ( field->psi[cell(i,j+1)] - field->psi[cell(i,j)] ) / params->dy;

		}
	  }
	}
}

//-----------------------------------------------------------------------------

void SetBoundary(StateField *field_old){

    for( int i = 0 ; i < params->Nx ; i++ ){

      //field_old->T[cell(i,params->Ny-1)] = field_old->T[cell(i,params->Ny-2)]; // Parede superior adiabática
      //field_old->T[cell(i,0)] = field_old->T[cell(i,1)]; // Parede superior adiabática

        for( int j = 0 ; j < params->Ny ; j++ ){

            // Inflow
            int mid = params->Ny / 2;
               if(j < mid) field_old->u[cell_u(1,j)]   = 1.0;
               else field_old->u[cell_u(1,j)]   = 1.5;

            if(field_old->type[cell(i,j)] & CELL_INFLOW){

               field_old->v[cell_v(i,j)] = - field_old->v[cell_v(i+1,j)];
               field_old->v[cell_v(i,j+1)] = - field_old->v[cell_v(i+1,j+1)];
               //field_old->T[cell(i,j)] = 0.0;
            }

            // Outflow
            else if(field_old->type[cell(i,j)] & CELL_OUTFLOW){
               field_old->u[cell_u(i,j)] = field_old->u[cell_u(i-1,j)];
               field_old->v[cell_v(i,j)] = field_old->v[cell_v(i-1,j)];
               field_old->T[cell(i,j)] = field_old->T[cell(i-1,j)];
            }

            // No-slip
            else if(field_old->type[cell(i,j)] & CELL_NOSLIP && field_old->type[cell(i,j+1)] & CELL_FLUID && field_old->type[cell(i-1,j)] != CELL_FLUID){
               field_old->u[cell_u(i,j)] = - field_old->u[cell_u(i,j+1)];
            }

            else if(field_old->type[cell(i,j)] & CELL_NOSLIP && field_old->type[cell(i,j-1)] & CELL_FLUID && field_old->type[cell(i-1,j)] != CELL_FLUID){
               field_old->u[cell_u(i,j)] = - field_old->u[cell_u(i,j-1)];
            }

            else if(field_old->type[cell(i,j)] & CELL_NOSLIP && field_old->type[cell(i+1,j)] & CELL_FLUID && field_old->type[cell(i,j-1)] != CELL_FLUID){
               field_old->v[cell_v(i,j)] = - field_old->v[cell_v(i+1,j)];
            }

            else if(field_old->type[cell(i,j)] & CELL_NOSLIP && field_old->type[cell(i-1,j)] & CELL_FLUID && field_old->type[cell(i,j-1)] != CELL_FLUID){
               field_old->v[cell_v(i,j)] = - field_old->v[cell_v(i-1,j)];
            }

            // Free-slip
            else if(field_old->type[cell(i,j)] & CELL_FREESLIP && field_old->type[cell(i,j-1)] & (CELL_FLUID | CELL_INFLOW | CELL_OUTFLOW)){
               field_old->u[cell_u(i,j)] = field_old->u[cell_u(i,j-1)];
               field_old->u[cell_u(i+1,j)] = field_old->u[cell_u(i+1,j-1)];
               field_old->v[cell_v(i,j)] = 0.0;
               field_old->v[cell_v(i,j+1)] = - field_old->v[cell_v(i,j-1)];
               field_old->T[cell(i,j)] = field_old->T[cell(i,j-1)];
            }

            else if(field_old->type[cell(i,j)] & CELL_FREESLIP && field_old->type[cell(i,j+1)] & (CELL_FLUID | CELL_INFLOW | CELL_OUTFLOW)){
               field_old->u[cell_u(i,j)] = field_old->u[cell_u(i,j+1)];
               field_old->u[cell_u(i+1,j)] = field_old->u[cell_u(i+1,j+1)];
               field_old->v[cell_v(i,j+1)] = 0.0;
               field_old->T[cell(i,j)] = field_old->T[cell(i,j+1)];
            }

            else if(field_old->type[cell(i,j)] & CELL_FREESLIP && field_old->type[cell(i+1,j)] & CELL_FLUID){
               field_old->v[cell_v(i,j)] = field_old->v[cell_v(i+1,j)];
               //field_old->u[cell_u(i,j)] = - field_old->u[cell_u(i+2,j)];
               field_old->T[cell(i,j)] = field_old->T[cell(i+1,j)];
            }

            else if(field_old->type[cell(i,j)] & CELL_FREESLIP && field_old->type[cell(i-1,j)] & CELL_FLUID){
               field_old->v[cell_v(i,j)] = field_old->v[cell_v(i-1,j)];
               //field_old->u[cell_u(i+1,j)] = - field_old->u[cell_u(i-1,j)];
               field_old->T[cell(i,j)] = field_old->T[cell(i-1,j)];
            }



        }
    }

}

//-----------------------------------------------------------------------------

void GetStability(StateField *field){

  double dt, dt1, dt2, dt3, dtmin;

  double kvisco = params->viscosity / params->density;
  double alpha = params->condutivity / ( params->density * params->Cp );

  dt = params->dt;
  dt1 = fmin(params->dx/1.5, params->dy/1.5);
  dt2 = 1./(2.*kvisco) / ( 1./(params->dx*params->dx) + 1./(params->dy*params->dy) );
  dt3 = 1./(2.*alpha) / ( 1./(params->dx*params->dx) + 1./(params->dy*params->dy) );

  printf("O passo de tempo escolhido é dt = %f\n\ndt1 = %f\ndt2 = %f\ndt3 = %f", dt, dt1, dt2, dt3);

  //dtmin = fmin(dt1, dt2);
  dtmin = fmin(dt2, dt3); // Desconsiderando dt1

  if( dt < dtmin ){
    printf("\n\n ---------- Ra = %f ----------\n", params->Ra);
    printf("\n\n ---------- Pr = %f ----------\n", params->Pr);
    printf("\n\n ---------- Re = %f ----------\n", params->Re);
    printf("\n\nCONDICAO DE ESTABILIDADE SATISFEITA =) \n");
  }

  else{
    printf("\n\nCONDICAO DE ESTABILIDADE NÃO SATISFEITA =( \n\n");
    freeField(field);
    free(params);
    exit(1);
  }

}

//-----------------------------------------------------------------------------

void write_vtk(StateField *field, int frame) {

  char filename[64];
  sprintf(filename, "outputInst%04d.vtk", frame);

  FILE *fp = fopen(filename, "w");
  if (!fp) {
    perror("Erro ao abrir arquivo");
    exit(1);
  }

  // --------------------------------------------------------------
  // Cabeçalho
  // --------------------------------------------------------------
  fprintf(fp, "# vtk DataFile Version 2.0\n");
  fprintf(fp, "PPFlow\n");
  fprintf(fp, "ASCII\n");
  fprintf(fp, "DATASET RECTILINEAR_GRID\n");
  fprintf(fp, "DIMENSIONS %d %d 1\n", params->Nx+1, params->Ny+1);

  // --------------------------------------------------------------
  // Coordenadas
  // --------------------------------------------------------------
  fprintf(fp, "X_COORDINATES %d double\n", params->Nx+1);
  for (int i = 0; i <= params->Nx; i++)
    fprintf(fp, "%g ", i * params->dx);
  fprintf(fp, "\n");

  fprintf(fp, "Y_COORDINATES %d double\n", params->Ny+1);
  for (int j = 0; j <= params->Ny; j++)
    fprintf(fp, "%g ", j * params->dy);
  fprintf(fp, "\n");

  fprintf(fp, "Z_COORDINATES 1 double\n0.0\n");

  // --------------------------------------------------------------
  // DADOS NOS PONTOS
  // --------------------------------------------------------------
  fprintf(fp, "POINT_DATA %d\n", (params->Nx+1)*(params->Ny+1));

  // ==============================================================
  // u interpolado nos nós
  // ==============================================================
  fprintf(fp, "SCALARS u double 1\n");
  fprintf(fp, "LOOKUP_TABLE default\n");

  for (int j = 0; j <= params->Ny; j++) {
    for (int i = 0; i <= params->Nx; i++) {

      double u_node = 0.0;
      if (j < params->Ny && i > 0 && i < params->Nx)
        u_node = 0.5 * ( field->u[cell_u(i,j)] + field->u[cell_u(i-1,j)] );

      fprintf(fp, "%g\n", u_node);
    }
  }

  // ==============================================================
  // v interpolado nos nós
  // ==============================================================
  fprintf(fp, "SCALARS v double 1\n");
  fprintf(fp, "LOOKUP_TABLE default\n");

  for (int j = 0; j <= params->Ny; j++) {
    for (int i = 0; i <= params->Nx; i++) {

      double v_node = 0.0;
      if (i < params->Nx && j > 0 && j < params->Ny)
        v_node = 0.5 * ( field->v[cell_v(i,j)] + field->v[cell_v(i,j-1)] );

      fprintf(fp, "%g\n", v_node);
    }
  }

  // ==============================================================
  // pressão nos nós
  // ==============================================================
  fprintf(fp, "SCALARS pressao double 1\n");
  fprintf(fp, "LOOKUP_TABLE default\n");

  for (int j = 0; j <= params->Ny; j++) {
    for (int i = 0; i <= params->Nx; i++) {

      double p_node = 0.0;
      if (i < params->Nx && j < params->Ny)
        p_node = field->p[cell(i,j)];

      fprintf(fp, "%g\n", p_node);
    }
  }

  // ==============================================================
  // Temperatura nos nós
  // ==============================================================
  fprintf(fp, "SCALARS temperatura double 1\n");
  fprintf(fp, "LOOKUP_TABLE default\n");

  for (int j = 0; j <= params->Ny; j++) {
    for (int i = 0; i <= params->Nx; i++) {

      double T_node = 0.0;
      if (i < params->Nx && j < params->Ny)
        T_node = field->T[cell(i,j)];

      fprintf(fp, "%g\n", T_node);
    }
  }

  // ==============================================================
  // psi nos nós
  // ==============================================================
  fprintf(fp, "SCALARS psi double 1\n");
  fprintf(fp, "LOOKUP_TABLE default\n");

  for (int j = 0; j <= params->Ny; j++) {
    for (int i = 0; i <= params->Nx; i++) {

      double psi_node = 0.0;
      if (i < params->Nx && j < params->Ny)
        psi_node = field->psi[cell(i,j)];

      fprintf(fp, "%g\n", psi_node);
    }
  }

  // ==============================================================
  // type (tipo da célula) nos nós
  // ==============================================================
  fprintf(fp, "SCALARS type double 1\n");
  fprintf(fp, "LOOKUP_TABLE default\n");

  for (int j = 0; j <= params->Ny; j++) {
    for (int i = 0; i <= params->Nx; i++) {

      double type_node = 0.0;
      if (i < params->Nx && j < params->Ny)
        type_node = (double) field->type[cell(i,j)];

      fprintf(fp, "%g\n", type_node);
    }
  }

  // ==============================================================
  // vetor velocidade (u,v)
  // ==============================================================
  fprintf(fp, "VECTORS velocidade double\n");

  for (int j = 0; j <= params->Ny; j++) {
    for (int i = 0; i <= params->Nx; i++) {

      double u_node = 0.0;
      double v_node = 0.0;

      if (j < params->Ny && i > 0 && i < params->Nx)
        u_node = 0.5 * ( field->u[cell_u(i,j)] + field->u[cell_u(i-1,j)] );

      if (i < params->Nx && j > 0 && j < params->Ny)
        v_node = 0.5 * ( field->v[cell_v(i,j)] + field->v[cell_v(i,j-1)] );

      fprintf(fp, "%g %g 0.0\n", u_node, v_node);
    }
  }

  fclose(fp);
}

void print_type(int *type){

  printf("\n\n");
  for( int j = params->Ny - 1 ; j >= 0 ; j--){
	for( int i = 0 ; i < params->Nx ; i++ ){
	  printf("%d ", type[cell(i,j)]);
	}
	printf("\n");
  }

  return;
}

//-----------------------------------------------------------------------------

void print_p(double *p){

  printf("\n\n");
  for( int j = params->Ny - 2 ; j >= 0 ; j--){
	for( int i = 0 ; i < params->Nx - 1 ; i++ ){
	  printf("%f ", p[cell(i,j)]);
	}
	printf("\n");
  }

  return;
}

//-----------------------------------------------------------------------------

void print_T(double *T){

  printf("\n\n");
  for( int j = params->Ny - 2 ; j >= 0 ; j--){
	for( int i = 0 ; i < params->Nx - 1 ; i++ ){
	  printf("%f ", T[cell(i,j)]);
	}
	printf("\n");
  }

  return;
}

//-----------------------------------------------------------------------------

void print_u(double *u){

  printf("\n\n");
  for( int j = params->Ny - 1 ; j >= 0 ; j--){
	for( int i = 0 ; i < params->Nx + 1 ; i++ ){
	  printf("%.0f ", u[cell_u(i,j)]);
	}
	printf("\n");
  }

  return;
}

//-----------------------------------------------------------------------------

StateField *sf_alloc() {

  StateField *field = calloc(1, sizeof(StateField));

  field->u    = (double *) calloc((params->Nx+1) *  params->Ny,    sizeof(double));
  field->v    = (double *) calloc( params->Nx    * (params->Ny+1), sizeof(double));
  field->psi  = (double *) calloc( params->Nx    *  params->Ny,    sizeof(double));
  field->p    = (double *) calloc( params->Nx    *  params->Ny,    sizeof(double));
  field->T    = (double *) calloc( params->Nx    *  params->Ny,    sizeof(double));
  field->type = (int *)    calloc( params->Nx    *  params->Ny,    sizeof(int));

  return field;

}

//-----------------------------------------------------------------------------

void freeField(StateField *field) {

  free(field->u);
  free(field->v);
  free(field->psi);
  free(field->p);
  free(field->T);
  free(field->type);
  free(field);

}

//-----------------------------------------------------------------------------

// Creates a copy of sf

StateField *fieldCopy(StateField *field) {

  StateField *field_new = sf_alloc();

  memcpy(field_new->u,    field->u,    (params->Nx+1) *  params->Ny    * sizeof(double));
  memcpy(field_new->v,    field->v,     params->Nx    * (params->Ny+1) * sizeof(double));
  memcpy(field_new->psi,  field->psi,   params->Nx    *  params->Ny    * sizeof(double));
  memcpy(field_new->p,    field->p,     params->Nx    *  params->Ny    * sizeof(double));
  memcpy(field_new->T,    field->T,     params->Nx    *  params->Ny    * sizeof(double));
  memcpy(field_new->type, field->type,  params->Nx    *  params->Ny    * sizeof(int));

  return field_new;
}

//-----------------------------------------------------------------------------

