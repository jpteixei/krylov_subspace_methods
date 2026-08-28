#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <windows.h>
#include <string.h>

/*
Resolve o problema -laplaciano phi = f
*/

#define PI 3.14159265358979323846

#define ax 0
#define bx 1
#define ay 0
#define by 1

#define N_x 256
#define N_y 256

#define NUMBER_POINTS_IN_A_COLUMN (N_x - 1)
#define NUMBER_POINTS_IN_A_ROW (N_y - 1)
#define NUMBER_ROWS ((N_x - 1) * (N_y - 1))
#define NUMBER_COLUMNS (N_x - 1) * (N_y - 1)
#define CORNER_UNKNOWN 4
#define BOUNDARY_UNKNOWN (2 * (N_x - 3) + 2 * (N_y - 3))
#define TOTAL_UNKNOWN ((N_x - 1) * (N_y - 1))
#define CENTRAL_UNKNOWN (TOTAL_UNKNOWN - BOUNDARY_UNKNOWN - CORNER_UNKNOWN)
#define TOTAL_VALUES_MATRIX (3 * CORNER_UNKNOWN + 4 * BOUNDARY_UNKNOWN + 5 * CENTRAL_UNKNOWN)

#define MAX_ITER 100000
#define TOL 1e-9

typedef struct{

    size_t n_rows; //number of rows
    size_t n_cols; // number of columns
    size_t n_nz; //number of non-zero elements
    size_t *row_ptrs; // row pointer -> último elemento é o nnz
    size_t *col_index; // columns index
    double *values;

}Sparse_CSR;

typedef struct {

    size_t col_index;
    double values;

}Entry;

typedef struct {

    double* vector;
    size_t vector_size;
	size_t n_nz;

}Simple_vector;
/// ---------------------------------------------------------------------------------///
/*
                                CSR Library
*/
/// ---------------------------------------------------------------------------------///
void print_sparse_matrix(Sparse_CSR *);
void print_vector(const Simple_vector *);
void add_sparse_matrix(const Sparse_CSR *, const Sparse_CSR *, Sparse_CSR *);
void sub_sparse_matrix(const Sparse_CSR *, const Sparse_CSR *, Sparse_CSR *);
void add_vector(const Simple_vector *, const Simple_vector *, Simple_vector *);
void sub_vector(const Simple_vector *, const Simple_vector *, Simple_vector *);
void innitialize_vector_with_zero(Simple_vector* vector, size_t number_zeros);
void transpose_matrix(Sparse_CSR*, Sparse_CSR*);
void matrix_times_vector(Sparse_CSR*, Simple_vector* , Simple_vector* );
void vector_times_vector(Simple_vector*, Simple_vector*, Simple_vector*);
void scalar_times_vector(Simple_vector*, double, Simple_vector*);
double sum_vector_elements_into_scalar(Simple_vector*);
void create_identity_matrix(Sparse_CSR *, size_t number_rows);
double max_abs_in_vector(Simple_vector *);
void erase_vector(Simple_vector *);
void copy_vector(Simple_vector *, Simple_vector *);

///Erro metrics
double compute_vectorial_l2norm(Simple_vector *, Simple_vector *);
double compute_vectorial_infnorm(Simple_vector *, Simple_vector *);

///Export tools
void export_vector_in_txt(Simple_vector *, const char *);
void export_matrix_in_csr_format_txt(Sparse_CSR *, const char *);
void export_matrix_txt(Sparse_CSR *, const char *);

///Memory Management

void free_CSR(Sparse_CSR *);
void free_vector(Simple_vector *);


/// ---------------------------------------------------------------------------------///
/*
                                Specific Problem
*/
/// ---------------------------------------------------------------------------------///
void create_discretization_matrix(Sparse_CSR *);
void create_rhs_vector(Simple_vector *, double dx, double dy);
int compare_by_col(const void *a, const void *b);
double rhs_function(int i, int j, double dx, double dy);
double boundary_function(int i, int j, double dx, double dy);
double analytical_solution(double xi, double yj);
void analytical_solution_vector_creator(Simple_vector*, double, double);

///Error metrics
double compute_weighted_vectorial_l2norm(Simple_vector *, Simple_vector*,double, double);

///Export tools
void export_result(Simple_vector *, double, double, const char *);
void export_analytical_result(Simple_vector *, double, double, const char*);
void export_error_result(Simple_vector *, Simple_vector *, double, double, const char*);
void export_residual_results(Simple_vector* RESIDUAL, size_t iter);

int main()
{
    Sparse_CSR A_CSR;
    Simple_vector B_VECTOR;
    Simple_vector X_VECTOR;
    Simple_vector R_VECTOR;
    Simple_vector R_SHADOW_VECTOR;
    Simple_vector LAST_R_VECTOR;
    Simple_vector P_VECTOR;
    Simple_vector U_VECTOR;
    Simple_vector Q_VECTOR;
    Simple_vector AUX1_VECTOR;
    Simple_vector AUX2_VECTOR;
    Simple_vector AUX3_VECTOR;

    Simple_vector ANALYTICAL_SOLUTION_VECTOR;


    double dx = ((double)(bx - ax) / (double)N_x);
    double dy = ((double)(by - ay) / (double)N_y);

	///--------------------------------------------------------------///
	///	 Residual Export (temporary)

	Simple_vector RESIDUAL_VECTOR;
	RESIDUAL_VECTOR.vector = malloc((MAX_ITER + 1) * sizeof(double));

	///--------------------------------------------------------------///

    create_discretization_matrix(&A_CSR);
    create_rhs_vector(&B_VECTOR, dx, dy);
    innitialize_vector_with_zero(&X_VECTOR, TOTAL_UNKNOWN);
    innitialize_vector_with_zero(&R_VECTOR, TOTAL_UNKNOWN);
    innitialize_vector_with_zero(&R_SHADOW_VECTOR, TOTAL_UNKNOWN);
    innitialize_vector_with_zero(&LAST_R_VECTOR, TOTAL_UNKNOWN);
    innitialize_vector_with_zero(&P_VECTOR, TOTAL_UNKNOWN);
    innitialize_vector_with_zero(&U_VECTOR, TOTAL_UNKNOWN);
    innitialize_vector_with_zero(&Q_VECTOR, TOTAL_UNKNOWN);
    innitialize_vector_with_zero(&AUX1_VECTOR, TOTAL_UNKNOWN);
    innitialize_vector_with_zero(&AUX2_VECTOR, TOTAL_UNKNOWN);
    innitialize_vector_with_zero(&AUX3_VECTOR, TOTAL_UNKNOWN);
    innitialize_vector_with_zero(&ANALYTICAL_SOLUTION_VECTOR, TOTAL_UNKNOWN);

    double alpha = 0, beta = 0, aux1 = 0, aux2 = 0, aux3 = 0;

	double residuo;

    matrix_times_vector(&A_CSR, &X_VECTOR, &AUX1_VECTOR); //AUX_AX_VECTOR = A*X

    sub_vector(&B_VECTOR, &AUX1_VECTOR, &R_VECTOR); //R0 = b - AUX_AX_VECTOR
    erase_vector(&AUX1_VECTOR);

    copy_vector(&R_VECTOR, &P_VECTOR); //P0 = R0
    copy_vector(&R_VECTOR, &U_VECTOR); //U0 = R0
    copy_vector(&R_VECTOR, &R_SHADOW_VECTOR);

    int k = 0;

	LARGE_INTEGER frequency, start, end;
    QueryPerformanceFrequency(&frequency);
    QueryPerformanceCounter(&start);

    while(k < MAX_ITER){
        vector_times_vector(&R_VECTOR, &R_SHADOW_VECTOR, &AUX1_VECTOR); // R,R_0
        aux1 = sum_vector_elements_into_scalar(&AUX1_VECTOR); // <R,R_0>
        erase_vector(&AUX1_VECTOR);

        matrix_times_vector(&A_CSR, &P_VECTOR, &AUX1_VECTOR); // A*p
        vector_times_vector(&AUX1_VECTOR, &R_SHADOW_VECTOR,&AUX2_VECTOR); // A*p,R_0
        aux2 = sum_vector_elements_into_scalar(&AUX2_VECTOR); // <A*p,R_0>
        //erase_vector(&AUX1_VECTOR);
        erase_vector(&AUX2_VECTOR);
		if(aux2 < 1e-30){
			printf("Divisao por zero detectada, encerrando o programa.\n");
			break;
		}
        alpha = aux1 / aux2; // <R,R_0> / <A*p,R_0>
        aux1 = 0;
        aux2 = 0;

        scalar_times_vector(&AUX1_VECTOR, alpha, &AUX1_VECTOR); // alpha * A*p
        sub_vector(&U_VECTOR, &AUX1_VECTOR, &Q_VECTOR); // Q = U - alpha*A*p
        erase_vector(&AUX1_VECTOR);

        add_vector(&U_VECTOR, &Q_VECTOR, &AUX1_VECTOR); // U + Q
        scalar_times_vector(&AUX1_VECTOR, alpha, &AUX1_VECTOR); // alpha*(U + Q)
        add_vector(&X_VECTOR, &AUX1_VECTOR, &X_VECTOR); // X = X + alpha*(U + Q)
        erase_vector(&AUX1_VECTOR);

        add_vector(&U_VECTOR, &Q_VECTOR, &AUX1_VECTOR); // U + Q
        matrix_times_vector(&A_CSR, &AUX1_VECTOR, &AUX2_VECTOR); // A*(U + Q)
        scalar_times_vector(&AUX2_VECTOR, alpha, &AUX2_VECTOR); // alpha*A*(U + Q)
        copy_vector(&R_VECTOR, &LAST_R_VECTOR); // Guarda R anterior
        sub_vector(&R_VECTOR, &AUX2_VECTOR, &R_VECTOR); // R = R - alpha*A*(U + Q)
        //print_vector(&R_VECTOR);
        //printf("\n");

        residuo = fabs(max_abs_in_vector(&R_VECTOR));
		RESIDUAL_VECTOR.vector[k] = residuo;

        if(residuo < TOL){
            k++;
            break;
        }
		
        erase_vector(&AUX1_VECTOR);
        erase_vector(&AUX2_VECTOR);

        vector_times_vector(&R_VECTOR, &R_SHADOW_VECTOR, &AUX1_VECTOR); // R,R_0
        aux1 = sum_vector_elements_into_scalar(&AUX1_VECTOR); // <R,R_0>
        vector_times_vector(&LAST_R_VECTOR, &R_SHADOW_VECTOR, &AUX2_VECTOR); // LAST_R,R_0
        aux2 = sum_vector_elements_into_scalar(&AUX2_VECTOR); // <LAST_R,R_0>
        beta = aux1/aux2; // <R,R_0> / <LAST_R,R_0>
        aux1 = 0;
        aux2 = 0;
        erase_vector(&AUX1_VECTOR);
        erase_vector(&AUX2_VECTOR);

        scalar_times_vector(&Q_VECTOR, beta, &AUX1_VECTOR); //AUX1 = b*Q
        add_vector(&R_VECTOR, &AUX1_VECTOR, &U_VECTOR); // U = R + b*Q
        erase_vector(&AUX1_VECTOR);
        erase_vector(&AUX2_VECTOR);

        scalar_times_vector(&P_VECTOR, beta, &AUX1_VECTOR);
        add_vector(&Q_VECTOR, &AUX1_VECTOR, &AUX2_VECTOR); // AUX2 = Q + b*P

        scalar_times_vector(&AUX2_VECTOR, beta, &AUX2_VECTOR);
        add_vector(&U_VECTOR, &AUX2_VECTOR, &P_VECTOR);


        k++;
    }

	QueryPerformanceCounter(&end);
    double elapsedTime = (double)(end.QuadPart - start.QuadPart) / frequency.QuadPart;
    printf("Tempo de execucao: %f segundos\n", elapsedTime);

	///--------------------------------------------------------------///
	///	 Residual Export (temporary)
	RESIDUAL_VECTOR.n_nz = 0;
	RESIDUAL_VECTOR.vector_size = k;
	RESIDUAL_VECTOR.vector = realloc(RESIDUAL_VECTOR.vector,(k + 1) * sizeof(double));
	export_residual_results(&RESIDUAL_VECTOR, k);
	///--------------------------------------------------------------///

    /// First Free Memory
    free_CSR(&A_CSR);
    free_vector(&B_VECTOR);

	printf("%residuo = %5e\n", residuo);

    ///Error Analysis
    analytical_solution_vector_creator(&ANALYTICAL_SOLUTION_VECTOR, dx, dy);
    printf("Numero de iteracoes: %d\n", k);
    double l2norm = compute_vectorial_l2norm(&ANALYTICAL_SOLUTION_VECTOR, &X_VECTOR);
    double weighted_l2norm = compute_weighted_vectorial_l2norm(&ANALYTICAL_SOLUTION_VECTOR, &X_VECTOR, dx, dy);
    double l1norm = compute_vectorial_infnorm(&ANALYTICAL_SOLUTION_VECTOR, &X_VECTOR);
    printf("L2NORM: %5e\n", l2norm);
    printf("WEIGHTED_L2NORM: %5e\n", weighted_l2norm);
    printf("INFNORM: %5e\n", l1norm);

    ///Export results
    export_result(&X_VECTOR, dx, dy, "sol_numerica.txt");
    export_analytical_result(&ANALYTICAL_SOLUTION_VECTOR, dx, dy, "sol_analitica.txt");
    export_error_result(&ANALYTICAL_SOLUTION_VECTOR, &X_VECTOR, dx, dy, "error.txt");

    ///Second Memory Free

    free_vector(&X_VECTOR);
    free_vector(&ANALYTICAL_SOLUTION_VECTOR);

    return 0;
}

/// ---------------------------------------------------------------------------------///
/*
                                CSR Library
*/
/// ---------------------------------------------------------------------------------///
void print_sparse_matrix(Sparse_CSR *A_CSR){

    for (size_t i = 0; i < A_CSR->n_rows; i++) {
        size_t start = A_CSR->row_ptrs[i];
        size_t end = A_CSR->row_ptrs[i + 1];
        size_t k = start;

        for (size_t j = 0; j < A_CSR->n_cols; j++) {
            if (k < end && A_CSR->col_index[k] == j) {
                printf("%5.1f ", A_CSR->values[k]);
                k++;
            } else {
                printf("%5.1f ", 0.0);
            }
        }
        printf("\n");
    }
}

void print_vector(const Simple_vector *rhs){

    for(int k = 0; k < rhs->vector_size; k++){

        printf("%f, ", rhs->vector[k]);
    }

}

void add_sparse_matrix(const Sparse_CSR *A, const Sparse_CSR *B, Sparse_CSR *C) {

    C->n_rows = A->n_rows;
    C->n_cols = A->n_cols;
    C->n_nz = 0;
    C->row_ptrs = malloc((C->n_rows + 1) * sizeof(size_t));
    C->col_index = malloc((A->n_nz + B->n_nz) * sizeof(size_t));
    C->values = malloc((A->n_nz + B->n_nz) * sizeof(double));

    size_t nnz_counter = 0;

    for (size_t row = 0; row < A->n_rows; row++) {
        size_t i = A->row_ptrs[row];
        size_t j = B->row_ptrs[row];
        size_t endA = A->row_ptrs[row + 1];
        size_t endB = B->row_ptrs[row + 1];

        C->row_ptrs[row] = nnz_counter;

        while (i < endA || j < endB) {
            if (i < endA && (j >= endB || A->col_index[i] < B->col_index[j])) {
                C->col_index[nnz_counter] = A->col_index[i];
                C->values[nnz_counter] = A->values[i];
                i++;
            } else if (j < endB && (i >= endA || B->col_index[j] < A->col_index[i])) {
                C->col_index[nnz_counter] = B->col_index[j];
                C->values[nnz_counter] = B->values[j];
                j++;
            } else {
                C->col_index[nnz_counter] = A->col_index[i];
                C->values[nnz_counter] = A->values[i] + B->values[j];
                i++;
                j++;
            }
            nnz_counter++;
        }
    }
    C->row_ptrs[C->n_rows] = nnz_counter;

    C->n_nz = nnz_counter;
}

void sub_sparse_matrix(const Sparse_CSR* A, const Sparse_CSR* B, Sparse_CSR *C) {
    // Faz C = A - B
    C->n_rows = A->n_rows;
    C->n_cols = A->n_cols;
    C->n_nz = 0;
    C->row_ptrs = malloc((C->n_rows + 1) * sizeof(size_t));
    C->col_index = malloc((A->n_nz + B->n_nz) * sizeof(size_t));
    C->values = malloc((A->n_nz + B->n_nz) * sizeof(double));

    size_t nnz_counter = 0;

    for (size_t row = 0; row < A->n_rows; row++) {
        size_t i = A->row_ptrs[row];
        size_t j = B->row_ptrs[row];
        size_t endA = A->row_ptrs[row + 1];
        size_t endB = B->row_ptrs[row + 1];

        C->row_ptrs[row] = nnz_counter;

        while (i < endA || j < endB) {
            if (i < endA && (j >= endB || A->col_index[i] < B->col_index[j])) {
                C->col_index[nnz_counter] = A->col_index[i];
                C->values[nnz_counter] = A->values[i];
                i++;
            } else if (j < endB && (i >= endA || B->col_index[j] < A->col_index[i])) {
                C->col_index[nnz_counter] = B->col_index[j];
                C->values[nnz_counter] = - B->values[j];
                j++;
            } else {
                C->col_index[nnz_counter] = A->col_index[i];
                C->values[nnz_counter] = A->values[i] - B->values[j];
                i++;
                j++;
            }
            nnz_counter++;
        }
    }
    C->row_ptrs[C->n_rows] = nnz_counter;

    C->n_nz = nnz_counter;

}

void add_vector(const Simple_vector *A_VEC, const Simple_vector *B_VEC, Simple_vector *C_VEC) {
    //C_VEC = A_VEC + B_VEC
    if(A_VEC->vector_size != B_VEC->vector_size || A_VEC->vector_size != C_VEC->vector_size){
        printf("impossível somar vetores de tamanhos diferentes");
        return;
    }
    /*C_VEC->vector_size = A_VEC->vector_size;
    C_VEC->vector = malloc((C_VEC->vector_size + 1) * sizeof(double));*/
    for(int k = 0; k < C_VEC->vector_size; k++){
            C_VEC->vector[k] = A_VEC->vector[k] + B_VEC->vector[k];


    }
}

void sub_vector(const Simple_vector *A_VEC, const Simple_vector *B_VEC, Simple_vector *C_VEC) {
    //C_VEC = A_VEC - B_VEC
    if(A_VEC->vector_size != B_VEC->vector_size || A_VEC->vector_size != C_VEC->vector_size){
        printf("impossível somar vetores de tamanhos diferentes");
        return;
    }
    /*C_VEC->vector_size = A_VEC->vector_size;
    C_VEC->vector = malloc((C_VEC->vector_size + 1) * sizeof(double));*/
    for(int k = 0; k < C_VEC->vector_size; k++){
            C_VEC->vector[k] = A_VEC->vector[k] - B_VEC->vector[k];


    }
}

void innitialize_vector_with_zero(Simple_vector *vector, size_t number_zeros){

    vector->vector_size = number_zeros;
    vector->vector = malloc((vector->vector_size + 1) * sizeof(double));

    for(int k = 0; k < vector->vector_size; k++){

        vector->vector[k] = 0.0;
    }

}

void transpose_matrix(Sparse_CSR* A, Sparse_CSR * B){
/*
O número de elementos em uma coluna na matriz A, será o número de elementos em uma linha
da matriz A_t.

Faz um vetor que conta o número de elementos de cada coluna da matriz A

A partir desta referência podemos saber onde está o inicio de cada linha da matriz transposta


*/
    B->n_nz = A->n_nz;
    B->n_cols = A->n_rows;
    B->n_rows = A->n_cols;
    B->row_ptrs = malloc((B->n_rows + 1) * sizeof(size_t));
    B->col_index = malloc((B->n_nz + 1) * sizeof(size_t));
    B->values = malloc((B->n_nz + 1) * sizeof(double));
    int* count_elements_in_column = calloc((A->n_rows + 1), sizeof(size_t));

    for (size_t i = 0; i < A->n_rows; i++) { //Conta número elementos em cada coluna de A
        for (size_t k = A->row_ptrs[i]; k < A->row_ptrs[i + 1]; k++) {
            size_t j = A->col_index[k];
            count_elements_in_column[j]++;

        }
    }

    B->row_ptrs[0] = 0;
    for(size_t i = 0; i < B->n_rows; i ++){ // Constrói o vetor de ponteiros de linha de A_t
        B->row_ptrs[i + 1] = count_elements_in_column[i] + B->row_ptrs[i];
    }
    B->row_ptrs[B->n_rows] = B->n_nz;


    size_t *next = calloc((B->n_rows + 1), sizeof(size_t)); //Vetor auxiliar next
    memcpy(next, B->row_ptrs, (B->n_rows + 1) * sizeof(size_t)); //Copia vetor de ponteiros de linha de A_t para next

    double *data_t = malloc((B->n_nz + 1) * sizeof(double)); //Vetor de valores temporário
    size_t *col_ind_t = malloc((B->n_nz + 1) * sizeof(size_t)); //Vetor de colunas temporário

    for (size_t row = 0; row < A->n_rows; row++) {
        for (size_t idx = A->row_ptrs[row]; idx < A->row_ptrs[row + 1]; idx++) { //idx = posição real no vetor values
            size_t col = A->col_index[idx]; //Col = Coluna do valor em A
            //printf("%d, ", col);
            size_t dest = next[col]; // Next[Col] -> Referência de início de linha em A_t (aponta para onde começar a escrever
                                    //no vetor values). Col é indice de linha na matriz transposta
            //printf("%d\n", dest);

            data_t[dest] = A->values[idx];
            //printf("%f\n", data_t[dest]);
            col_ind_t[dest] = row;

            next[col]++;
        }
    }

    /*for(int k = 0; k < 33; k ++){


        printf("%d, %d\n ", A->col_index[k], col_ind_t[k]);

    }
    //B->values = data_t;*/

    /*for(int k = 0; k< 33; k++){

        printf("%0.f, %0.f \n", A->values[k], B->values[k]);

    }*/

    memcpy(B->values, data_t, (B->n_nz + 1) * sizeof(double));
    memcpy(B->col_index, col_ind_t, (B->n_nz + 1) * sizeof(size_t));

    free(count_elements_in_column);
    free(data_t);
    free(col_ind_t);
}
void matrix_times_vector(Sparse_CSR* A_CSR, Simple_vector* B_VEC, Simple_vector* C_VEC){
    // C_VEC = A_CSR * B_VEC
    /*C_VEC->vector_size = B_VEC->vector_size;
    C_VEC->vector = malloc((C_VEC->vector_size + 1) * sizeof(double));*/

    for (int i = 0; i < C_VEC->vector_size; i++) {
        C_VEC->vector[i] = 0.0;
    }


    for(int row = 0; row < A_CSR->n_rows; row++){
        for(int k = A_CSR->row_ptrs[row]; k < A_CSR->row_ptrs[row + 1]; k++){
            size_t j = A_CSR->col_index[k];
            C_VEC->vector[row] += A_CSR->values[k] * B_VEC->vector[j];
        }
    }
}

void vector_times_vector(Simple_vector* A_VEC, Simple_vector* B_VEC, Simple_vector* C_VEC) {
    //C_VEC = A_VEC * B_VEC
    if(A_VEC->vector_size != B_VEC->vector_size || A_VEC->vector_size != C_VEC->vector_size){
        printf("impossível somar vetores de tamanhos diferentes");
        return;
    }

    for(int k = 0; k < C_VEC->vector_size; k ++) {

        C_VEC->vector[k] = A_VEC->vector[k] * B_VEC->vector[k];

    }

}

void scalar_times_vector(Simple_vector* A_VEC, double scalar, Simple_vector* C_VEC) {

    //C_VEC = A_VEC * scalar

    if(A_VEC->vector_size != C_VEC->vector_size){
        printf("Impossível realizar a operação: Vetor entrada e saída tem tamanhos diferentes");
        return;
    }

    for(int k = 0; k < A_VEC->vector_size; k++){

        C_VEC->vector[k] = A_VEC->vector[k] * scalar;

    }

}

double sum_vector_elements_into_scalar(Simple_vector* V_VEC){

    double sum = 0;

    for(int k = 0; k < V_VEC->vector_size; k++){
        sum+=V_VEC->vector[k];
    }
    return sum;

}

void create_identity_matrix(Sparse_CSR *A_CSR, size_t number_rows) {
    A_CSR->col_index = malloc((number_rows + 1) * sizeof(size_t));
    A_CSR->row_ptrs = malloc((number_rows + 1) * sizeof(size_t));
    A_CSR->values = malloc((number_rows + 1) * sizeof(double));
    A_CSR->n_nz = number_rows;
    A_CSR->n_cols = number_rows;
    A_CSR->n_rows = number_rows;

    size_t value_counter = 0;
    size_t nnz_counter = 0;

    A_CSR->row_ptrs[value_counter] = 0;

    for(int j = 0; j < number_rows; j++){
        for(int i = 0; i < number_rows; i++){
            if(i == j){
                A_CSR->values[value_counter] = 1.0;
                A_CSR->col_index[value_counter] = i;
                value_counter++;
                nnz_counter++;
            }
        }
        A_CSR->row_ptrs[j + 1] = nnz_counter;
    }

}

double max_abs_in_vector(Simple_vector *VEC) {

    double max_value = fabs(VEC->vector[0]);

    for(int k = 0; k < VEC->vector_size; k++) {

        if(fabs(VEC->vector[k]) > max_value){
            max_value = fabs(VEC->vector[k]);
        }
    }
    return max_value;

}

void erase_vector(Simple_vector *VEC){

    for(int k = 0; k < VEC->vector_size; k++){
        VEC->vector[k] = 0;
    }

}

void copy_vector(Simple_vector *A_VEC, Simple_vector *B_VEC){

    //B = Copy(A)
    if(A_VEC->vector_size != B_VEC->vector_size){
        printf("Impossível copiar vetores de tamanhos diferentes");
        return;
    }
    for(int k = 0; k < A_VEC->vector_size; k++){
        B_VEC->vector[k] = A_VEC->vector[k];
    }
}

///Error metrics
double compute_vectorial_l2norm(Simple_vector *ANALYTICAL, Simple_vector *APPROXIMATION){
    if(ANALYTICAL->vector_size != APPROXIMATION->vector_size){
        printf("Vetores de tamanho diferentes, impossivel calcular norma 2");
    }
    Simple_vector AUX;
    innitialize_vector_with_zero(&AUX, ANALYTICAL->vector_size);

    sub_vector(ANALYTICAL, APPROXIMATION, &AUX);

    for(int k = 0; k < AUX.vector_size; k++){

        AUX.vector[k] = AUX.vector[k] * AUX.vector[k];

    }
    double sum = sum_vector_elements_into_scalar(&AUX);
    double c = sqrt(sum);
    return c;


}

double compute_vectorial_infnorm(Simple_vector* ANALYTICAL, Simple_vector* APPROXIMATION){

    if(ANALYTICAL->vector_size != APPROXIMATION->vector_size){
        printf("Vetores de tamanho diferentes, impossivel calcular norma 1");
    }
    Simple_vector AUX;
    innitialize_vector_with_zero(&AUX, ANALYTICAL->vector_size);

    sub_vector(ANALYTICAL, APPROXIMATION, &AUX);

    double c = max_abs_in_vector(&AUX);
    return c;

}

///Export Tools

void export_vector_in_txt(Simple_vector *V_VEC, const char *nome_arquivo){

    FILE *arquivo = fopen(nome_arquivo, "w");

    if (arquivo == NULL) {
        printf("Erro ao abrir o arquivo %s!\n", nome_arquivo);
        return;
    }

    for(int k = 0; k < V_VEC->vector_size; k++){

        fprintf(arquivo, "%5e\n", V_VEC->vector[k]);

    }

    fclose(arquivo);
}

void export_matrix_in_csr_format_txt(Sparse_CSR *A_CSR, const char *nome_arquivo) {
    FILE *arquivo = fopen(nome_arquivo, "w");
    if (arquivo == NULL) {
        printf("Erro ao abrir o arquivo %s!\n", nome_arquivo);
        return;
    }

    int max_linhas = A_CSR->n_nz;
    if (A_CSR->n_rows + 1 > max_linhas) {
        max_linhas = A_CSR->n_rows + 1;
    }

    for (int i = 0; i < max_linhas; i++) {
        // Valor
        if (i < A_CSR->n_nz)
            fprintf(arquivo, "%-14.6e", A_CSR->values[i]);
        else
            fprintf(arquivo, "%-14s", " ");

        // row_ptr
        if (i < A_CSR->n_rows + 1)
            fprintf(arquivo, "%10zu", A_CSR->row_ptrs[i]);
        else
            fprintf(arquivo, "%10s", " ");

        // col_index
        if (i < A_CSR->n_nz)
            fprintf(arquivo, "%12zu", A_CSR->col_index[i]);
        else
            fprintf(arquivo, "%12s", " ");

        fprintf(arquivo, "\n");
    }

    fclose(arquivo);
}

void export_matrix_txt(Sparse_CSR *A_CSR, const char *nome_arquivo) {

    FILE *arquivo = fopen(nome_arquivo, "w");
    if (arquivo == NULL) {
        printf("Erro ao abrir o arquivo %s!\n", nome_arquivo);
        return;
    }

    for (size_t i = 0; i < A_CSR->n_rows; i++) {
        size_t start = A_CSR->row_ptrs[i];
        size_t end = A_CSR->row_ptrs[i + 1];
        size_t k = start;

        for (size_t j = 0; j < A_CSR->n_cols; j++) {
            if (k < end && A_CSR->col_index[k] == j) {
                fprintf(arquivo,"%5.1f ", A_CSR->values[k]);
                k++;
            } else {
                fprintf(arquivo,"%5.1f ", 0.0);
            }
        }
        fprintf(arquivo, "\n");
    }

    fclose(arquivo);
}

///Memory Management

void free_CSR(Sparse_CSR *CSR){

    free(CSR->col_index);
    free(CSR->row_ptrs);
    free(CSR->values);

}
void free_vector(Simple_vector* VEC){
    free(VEC->vector);
}

/// ---------------------------------------------------------------------------------///
/*
                                Specific Problem
*/
/// ---------------------------------------------------------------------------------///

void create_discretization_matrix(Sparse_CSR *A_CSR){
    A_CSR->n_rows = NUMBER_ROWS;
    A_CSR->n_cols = NUMBER_COLUMNS;
    A_CSR->n_nz = TOTAL_VALUES_MATRIX;
    A_CSR->row_ptrs = malloc((NUMBER_ROWS + 1) * sizeof(size_t));
    A_CSR->col_index = malloc((TOTAL_VALUES_MATRIX + 1) * sizeof(size_t));
    A_CSR->values = malloc((TOTAL_VALUES_MATRIX + 1) * sizeof(double));

    size_t n_nz_counter = 0;

    for(int j = 0; j < (N_y - 1); j++){
        for(int i = 0; i < (N_x - 1); i++){
            size_t count = 0;

            size_t actual_position = j * (N_x - 1) + i;
            Entry entries[5];

            //left
            if(i > 0) {
                entries[count].values = -1;
                entries[count].col_index = actual_position - 1;
                count++;
            }

            //center
            entries[count].values = 4;
            entries[count].col_index = actual_position;
            count++;
            //bottom
            if(j > 0){
                entries[count].values = -1;
                entries[count].col_index = actual_position - (NUMBER_POINTS_IN_A_ROW);
                count++;
            }
            //top
            if(j < (N_y - 2)){
                entries[count].values = -1;
                entries[count].col_index = actual_position + (NUMBER_POINTS_IN_A_ROW);
                count++;

            }

            //right
            if(i < (N_x - 2)) {
                entries[count].values = -1;
                entries[count].col_index = actual_position + 1;
                count++;
            }

            qsort(entries, count, sizeof(Entry), compare_by_col);

            A_CSR->row_ptrs[actual_position] = n_nz_counter;

            for(int k = 0; k < count; k++){
                A_CSR->values[n_nz_counter] = entries[k].values;
                A_CSR->col_index[n_nz_counter] = entries[k].col_index;
                n_nz_counter++;
                //printf("%f : %d, ", entries[k].values, (int) entries[k].col_index);
            }

        }
    }
    A_CSR->row_ptrs[NUMBER_ROWS] = n_nz_counter;

}

void create_rhs_vector(Simple_vector *rhs, double dx, double dy){
    rhs->vector = malloc((TOTAL_UNKNOWN + 1) * sizeof(double));
    size_t rhs_size_counter = 0;
    for(size_t j = 0; j < (N_y - 1); j++){
        for(size_t i = 0; i < (N_x - 1) ; i++){
            rhs->vector[j * (N_x - 1) + i] = dx * dx * rhs_function(i + 1, j + 1, dx, dy);
            //left
            if(i == 0) {
                rhs->vector[j * (N_x - 1) + i] = rhs->vector[j * (N_x - 1) + i] + boundary_function(i, j + 1, dx, dy);
            }
            //bottom
            if(j == 0){
                rhs->vector[j * (N_x - 1) + i] = rhs->vector[j * (N_x - 1) + i] + boundary_function(i + 1, j, dx, dy);
            }
            //top
            if(j == (N_y - 2)){
                rhs->vector[j * (N_x - 1) + i] = rhs->vector[j * (N_x - 1) + i] + boundary_function(i + 1, j + 2, dx, dy);
            }
            //right
            if(i == (N_x - 2)) {
                rhs->vector[j * (N_x - 1) + i] = rhs->vector[j * (N_x - 1) + i] + boundary_function(i + 2, j + 1, dx, dy);
            }
            rhs_size_counter++;
        }
    }
    rhs->vector_size = rhs_size_counter;
}

int compare_by_col(const void *a, const void *b) {
    const Entry *ea = (const Entry *)a;
    const Entry *eb = (const Entry *)b;

    if (ea->col_index < eb->col_index) return -1;
    if (ea->col_index > eb->col_index) return 1;
    return 0;
}

double rhs_function(int i, int j, double dx, double dy){

    double xi = dx * i, yj = dy * j;

    //return 8 * PI * PI * sin(2 * PI * xi) * sin(2 * PI * yj);
	//return - ((2 * (xi * xi * xi)) + (2 * (yj * yj * yj)) + (6 * xi * xi * yj) + (6 * xi * (yj * yj)));
    //return - exp(xi) * exp(yj);
    //return - exp(xi) * exp(yj) *(2*(1 - PI * PI) * sin(PI * xi) * cos(PI * yj) + 2 * PI * cos(PI *xi) * cos(PI * yj) - 2 * PI * sin(PI * xi) * sin(PI * yj));
	return -(((sin(yj) * sin(yj) + cos(xi) * cos(xi) - sin(xi) - cos(yj)))* exp(sin(xi)+cos(yj)));
}

double boundary_function(int i, int j, double dx, double dy) {

    double xi = dx * i, yj = dy * j;

    //return sin(2 * PI * xi) * sin(2 * PI * yj);
	//return ((xi * xi * xi) * (yj * yj)) + ((xi * xi) * (yj * yj * yj));
    //return + 0.5 * exp(xi) * exp(yj);
    //return exp(xi) * exp(yj) * sin(PI * xi) * cos(PI * yj);
	return exp(sin(xi)+cos(yj));

}

double analytical_solution(double xi, double yj){
    //return sin(2 * PI * xi) * sin(2 * PI * yj);
	//return ((xi * xi * xi) * (yj * yj)) + ((xi * xi) * (yj * yj * yj));
    //return + 0.5 * exp(xi) * exp(yj);
    //return exp(xi) * exp(yj) * sin(PI * xi) * cos(PI * yj);
	return exp(sin(xi)+cos(yj));
}

void analytical_solution_vector_creator(Simple_vector *solution_vector, double dx, double dy){
    solution_vector->vector = malloc((solution_vector->vector_size + 1) * sizeof(double));
    for(size_t j = 0; j < (N_y - 1); j++){
        for(size_t i = 0; i < (N_x - 1) ; i++){

            double xi = dx * (i + 1), yj = dy * (j + 1);
            solution_vector->vector[j * (N_x - 1) + i] = analytical_solution(xi, yj);

        }
    }
}

double compute_weighted_vectorial_l2norm(Simple_vector* ANALYTICAL, Simple_vector* APPROXIMATION,double dx, double dy){

    if(ANALYTICAL->vector_size != APPROXIMATION->vector_size){
        printf("Vetores de tamanho diferentes, impossivel calcular norma 2");
    }
    Simple_vector AUX;
    innitialize_vector_with_zero(&AUX, ANALYTICAL->vector_size);

    sub_vector(ANALYTICAL, APPROXIMATION, &AUX);

    for(int k = 0; k < AUX.vector_size; k++){

        AUX.vector[k] = AUX.vector[k] * AUX.vector[k] * dx * dy;

    }
    double sum = sum_vector_elements_into_scalar(&AUX);
    double c = sqrt(sum);
    return c;

}

void export_result(Simple_vector *VEC, double dx, double dy, const char *nome_arquivo) {

    FILE *arquivo = fopen(nome_arquivo, "w");

    if (arquivo == NULL) {
        printf("Erro ao abrir o arquivo %s!\n", nome_arquivo);
        return;
    }

    for(int i = 0; i < (N_y - 1); i++){
        for(int j = 0; j < (N_x - 1); j++){
            double xi = dx * i, yj = dy * j;
            fprintf(arquivo, "%-14.6e %-14.6e %-14.6e\n", xi, yj, VEC->vector[j * (N_x - 1) + i]);


        }
    }

    fclose(arquivo);

}

void export_analytical_result(Simple_vector *VEC, double dx, double dy, const char* nome_arquivo) {

    FILE *arquivo = fopen(nome_arquivo, "w");

    for(int i = 0; i < (N_y - 1); i++){
        for(int j = 0; j < (N_x - 1); j++){
            double xi = dx * i, yj = dy * j;
            fprintf(arquivo, "%-14.6e %-14.6e %-14.6e\n", xi, yj, VEC->vector[j * (N_x - 1) + i]);


        }

    }

    fclose(arquivo);


}

void export_error_result(Simple_vector* ANALYTICAL, Simple_vector* X_VEC, double dx, double dy, const char* nome_arquivo){

    FILE *arquivo = fopen(nome_arquivo, "w");

    for(int i = 0; i < (N_y - 1); i++){
        for(int j = 0; j < (N_x - 1); j++){
            double xi = dx * i, yj = dy * j;
            fprintf(arquivo, "%-14.6e %-14.6e %-14.6e\n", xi, yj, ANALYTICAL->vector[j * (N_x - 1) + i], X_VEC->vector[j * (N_x - 1) + i]);


        }

    }

    fclose(arquivo);

}

///--------------------------------------------------------------///
///	 Residual Export (temporary)
void export_residual_results(Simple_vector* RESIDUAL, size_t iter){

	FILE *arquivo = fopen("residual_results.txt", "w");

    for(size_t i = 0; i < RESIDUAL->vector_size; i++){

        fprintf(arquivo, "%d %-14.6e\n", i, RESIDUAL->vector[i]);

    }

    fclose(arquivo);

}
///--------------------------------------------------------------///
