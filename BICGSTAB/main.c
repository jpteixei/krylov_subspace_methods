/*
Resolve o problema -laplaciano phi = f
*/

#include <linalg.h>
#include <windows.h>

#define ax 0
#define bx 1
#define ay 0
#define by 1

#define N_x 6
#define N_y 6

#define NUMBER_POINTS_IN_A_COLUMN (N_x - 1)mak
#define NUMBER_POINTS_IN_A_ROW (N_y - 1)
#define NUMBER_ROWS ((N_x - 1) * (N_y - 1))
#define NUMBER_COLUMNS (N_x - 1) * (N_y - 1)
#define CORNER_UNKNOWN 4
#define BOUNDARY_UNKNOWN (2 * (N_x - 3) + 2 * (N_y - 3))
#define TOTAL_UNKNOWN ((N_x - 1) * (N_y - 1))
#define CENTRAL_UNKNOWN (TOTAL_UNKNOWN - BOUNDARY_UNKNOWN - CORNER_UNKNOWN)
#define TOTAL_VALUES_MATRIX (3 * CORNER_UNKNOWN + 4 * BOUNDARY_UNKNOWN + 5 * CENTRAL_UNKNOWN)

#define MAX_ITER 100
#define TOL 1e-9


/// ---------------------------------------------------------------------------------///
/*
                                CSR Library
*/
/// ---------------------------------------------------------------------------------///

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
//void export_residual_results(Simple_vector* RESIDUAL, size_t iter);
int main()
{
    Sparse_CSR A_CSR;
    Simple_vector B_VECTOR;
    Simple_vector X_VECTOR;
    Simple_vector R_VECTOR;
    Simple_vector R_SHADOW_VECTOR;
    Simple_vector LAST_R_VECTOR;
    Simple_vector P_VECTOR;
    Simple_vector S_VECTOR;

	///--------------------------------------------------------------///
	///	 Residual Export (temporary)

	Simple_vector RESIDUAL_VECTOR;
	RESIDUAL_VECTOR.vector = malloc((MAX_ITER + 1) * sizeof(double));

	///--------------------------------------------------------------///
    Simple_vector AUX1_VECTOR;
    Simple_vector AUX2_VECTOR;
    Simple_vector AUX3_VECTOR;

    Simple_vector ANALYTICAL_SOLUTION_VECTOR;

    double dx = ((double)(bx - ax) / (double)N_x);
    double dy = ((double)(by - ay) / (double)N_y);

	/*Teste matriz externa*/

	Sparse_COO A_COO = import_sparse_matrix_from_matrix_market_file("matrix.mtx");
	A_CSR = convert_coo_to_csr(&A_COO);
	//B_VECTOR = import_rhs_from_matrix_market_file("rhs.mtx");

	innitialize_vector_with_zero(&ANALYTICAL_SOLUTION_VECTOR, A_CSR.n_rows);
	ANALYTICAL_SOLUTION_VECTOR = create_aleatory_solution_vector(A_CSR.n_rows);

	B_VECTOR = create_manufactured_rhs_vector(&A_CSR, &ANALYTICAL_SOLUTION_VECTOR);

    //create_discretization_matrix(&A_CSR);
    //create_rhs_vector(&B_VECTOR, dx, dy);
    innitialize_vector_with_zero(&X_VECTOR, A_CSR.n_rows);
    innitialize_vector_with_zero(&R_VECTOR, A_CSR.n_rows);
    innitialize_vector_with_zero(&R_SHADOW_VECTOR, A_CSR.n_rows);
    innitialize_vector_with_zero(&LAST_R_VECTOR, A_CSR.n_rows);
    innitialize_vector_with_zero(&P_VECTOR, A_CSR.n_rows);
    innitialize_vector_with_zero(&S_VECTOR, A_CSR.n_rows);

    innitialize_vector_with_zero(&AUX1_VECTOR, A_CSR.n_rows);
    innitialize_vector_with_zero(&AUX2_VECTOR, A_CSR.n_rows);
    innitialize_vector_with_zero(&AUX3_VECTOR, A_CSR.n_rows);

    //innitialize_vector_with_zero(&ANALYTICAL_SOLUTION_VECTOR, A_CSR.n_rows);
	printf("oi");
    //analytical_solution_vector_creator(&ANALYTICAL_SOLUTION_VECTOR, dx, dy);

    matrix_times_vector(&A_CSR, &X_VECTOR, &AUX1_VECTOR);
    sub_vector(&B_VECTOR, &AUX1_VECTOR, &R_VECTOR);
    erase_vector(&AUX1_VECTOR);

    copy_vector(&R_VECTOR, &R_SHADOW_VECTOR); //R* = R
    copy_vector(&R_VECTOR, &P_VECTOR);  //P = R

    double alpha = 0, omega = 0, beta = 0;
    double aux1 = 0, aux2 = 0;

	double residuo;

    int k = 0;

	LARGE_INTEGER frequency, start, end;
    QueryPerformanceFrequency(&frequency);
    QueryPerformanceCounter(&start);
    while(k < MAX_ITER){

        vector_times_vector(&R_VECTOR, &R_SHADOW_VECTOR, &AUX1_VECTOR); //AUX1 = R * R*
        aux1 = sum_vector_elements_into_scalar(&AUX1_VECTOR);   //aux1 = sum_all_elements(R * R*)
        erase_vector(&AUX1_VECTOR);

        matrix_times_vector(&A_CSR, &P_VECTOR, &AUX1_VECTOR); //AUX1 = A_CSR * P_VECTOR
        vector_times_vector(&AUX1_VECTOR, &R_SHADOW_VECTOR, &AUX2_VECTOR); //AUX2 = (A_CSR * P_VECTOR) * R*
        aux2 = sum_vector_elements_into_scalar(&AUX2_VECTOR); //aux2 = sum_all_elements((A_CSR * P_VECTOR) * R*)
        erase_vector(&AUX2_VECTOR);

        alpha = aux1 / aux2; // alpha = sum_all_elements(R * R*) / sum_all_elements((A_CSR * P_VECTOR) * R*)
        aux1 = 0;
        aux2 = 0;

        scalar_times_vector(&AUX1_VECTOR, alpha, &AUX2_VECTOR); //AUX2 = alpha * ( A_CSR * P_VECTOR )
        sub_vector(&R_VECTOR, &AUX2_VECTOR, &S_VECTOR); //S = R - alpha * ( A_CSR * P_VECTOR )
        erase_vector(&AUX1_VECTOR);
        erase_vector(&AUX2_VECTOR);

        matrix_times_vector(&A_CSR, &S_VECTOR, &AUX1_VECTOR); //AUX1 = A_CSR * S
        vector_times_vector(&AUX1_VECTOR, &S_VECTOR, &AUX2_VECTOR); //AUX2 = (A_CSR * S) * S
        aux1 = sum_vector_elements_into_scalar(&AUX2_VECTOR); //aux1 = sum_all_elements( (A_CSR * S) * S )
        erase_vector(&AUX2_VECTOR);

        vector_times_vector(&AUX1_VECTOR, &AUX1_VECTOR, &AUX2_VECTOR); //AUX2 = (A_CSR * S) * (A_CSR * S)
        aux2 = sum_vector_elements_into_scalar(&AUX2_VECTOR); // aux2 = sum_all_elements((A_CSR * S) * (A_CSR * S))
        erase_vector(&AUX1_VECTOR);
        erase_vector(&AUX2_VECTOR);

        omega = aux1 / aux2; //omega = sum_all_elements( (A_CSR * S) * S ) / sum_all_elements((A_CSR * S) * (A_CSR * S))
        aux1 = 0;
        aux2 = 0;

        scalar_times_vector(&P_VECTOR, alpha, &AUX1_VECTOR); //AUX1 = alpha * P
        scalar_times_vector(&S_VECTOR, omega, &AUX2_VECTOR); //AUX2 = omega * S

        add_vector(&X_VECTOR, &AUX1_VECTOR, &X_VECTOR); //X = X + alpha * P
        add_vector(&X_VECTOR, &AUX2_VECTOR, &X_VECTOR); //X = X + omega * S
        erase_vector(&AUX1_VECTOR);
        erase_vector(&AUX2_VECTOR);

        copy_vector(&R_VECTOR, &LAST_R_VECTOR); //LAST_R = R

        matrix_times_vector(&A_CSR, &S_VECTOR, &AUX1_VECTOR); // AUX1 = A_CSR * S
        scalar_times_vector(&AUX1_VECTOR, omega, &AUX1_VECTOR); //AUX1 = omega * (A_CSR * S)
        sub_vector(&S_VECTOR, &AUX1_VECTOR, &R_VECTOR); // R = S - omega * (A_CSR * S)
        erase_vector(&AUX1_VECTOR);

        residuo = fabs(max_abs_in_vector(&R_VECTOR));
		RESIDUAL_VECTOR.vector[k] = residuo;
        if(residuo < TOL){
			k++;
            break;
        }

        vector_times_vector(&R_VECTOR, &R_SHADOW_VECTOR, &AUX1_VECTOR); // AUX1 = R * R*
        aux1 = sum_vector_elements_into_scalar(&AUX1_VECTOR); // aux1 = sum_all_elements(R * R*)
        erase_vector(&AUX1_VECTOR);

        vector_times_vector(&LAST_R_VECTOR, &R_SHADOW_VECTOR, &AUX2_VECTOR); //AUX2 = (LAST_R * R*)
        aux2 = sum_vector_elements_into_scalar(&AUX2_VECTOR); //aux2 = sum_all_elements(LAST_R * R*)
        erase_vector(&AUX2_VECTOR);

        beta = (aux1 / aux2) * (alpha / omega); //beta = (sum_all_elements(R * R*) / sum_all_elements(LAST_R * R*)) * (alpha / omega)
        aux1 = 0;
        aux2 = 0;

        matrix_times_vector(&A_CSR, &P_VECTOR, &AUX1_VECTOR); //AUX1 = A_CSR * P
        scalar_times_vector(&AUX1_VECTOR, omega, &AUX1_VECTOR); //AUX1 = omega * A_CSR * P
        sub_vector(&P_VECTOR, &AUX1_VECTOR, &AUX2_VECTOR); //AUX2 = P - (omega * A_CSR * P)
        scalar_times_vector(&AUX2_VECTOR, beta, &AUX2_VECTOR); //AUX2 = beta * (P - (omega * A_CSR * P))

        add_vector(&R_VECTOR, &AUX2_VECTOR, &P_VECTOR); //P = R + beta * (P - (omega * A_CSR * P))
        erase_vector(&AUX1_VECTOR);
        erase_vector(&AUX2_VECTOR);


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
	//export_residual_results(&RESIDUAL_VECTOR, k);
	///--------------------------------------------------------------///

    /// First Free Memory
    free_CSR(&A_CSR);
    free_vector(&B_VECTOR);

	printf("%residuo = %5e\n", residuo);

    ///Error Analysis
    //analytical_solution_vector_creator(&ANALYTICAL_SOLUTION_VECTOR, dx, dy);
    printf("Numero de iteracoes: %d\n", k);
    double l2norm = compute_vectorial_l2norm(&ANALYTICAL_SOLUTION_VECTOR, &X_VECTOR);
    //double weighted_l2norm = compute_weighted_vectorial_l2norm(&ANALYTICAL_SOLUTION_VECTOR, &X_VECTOR, dx, dy);
    double infnorm = compute_vectorial_infnorm(&ANALYTICAL_SOLUTION_VECTOR, &X_VECTOR);
    printf("L2NORM: %5e\n", l2norm);
    //printf("WEIGHTED_L2NORM: %5e\n", weighted_l2norm);
    printf("INFNORM: %5e\n", infnorm);

    ///Export results
    //export_result(&X_VECTOR, dx, dy, "sol_numerica.txt");
    //export_analytical_result(&ANALYTICAL_SOLUTION_VECTOR, dx, dy, "sol_analitica.txt");
    //export_error_result(&ANALYTICAL_SOLUTION_VECTOR, &X_VECTOR, dx, dy, "error.txt");

	export_vector_in_txt(&X_VECTOR, "solution_vector.txt");
	export_vector_in_txt(&ANALYTICAL_SOLUTION_VECTOR, "analytical_solution_vector.txt");
	export_vector_in_txt(&B_VECTOR, "rhs_vector.txt");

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
            entries[count].values = 2;
            entries[count].col_index = actual_position;
            count++;

            //bottom
            /*if(j > 0){
                entries[count].values = -1;
                entries[count].col_index = actual_position - (NUMBER_POINTS_IN_A_ROW);
                count++;
            }*/
            //top
            /*if(j < (N_y - 2)){
                entries[count].values = -1;
                entries[count].col_index = actual_position + (NUMBER_POINTS_IN_A_ROW);
                count++;

            }*/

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

    //return exp(xi) * exp(yj) * sin(PI * xi) * cos(PI * yj);
	//return ((xi * xi * xi) * (yj * yj)) + ((xi * xi) * (yj * yj * yj));
    //return sin(2 * PI * xi) * sin(2 * PI * yj);
    //return 0.5 * exp(xi) * exp(yj);
	return exp(sin(xi)+cos(yj));

}

double analytical_solution(double xi, double yj){
    //return sin(2 * PI * xi) * sin(2 * PI * yj);
	//return ((xi * xi * xi) * (yj * yj)) + ((xi * xi) * (yj * yj * yj));
    //return 0.5 * exp(xi) * exp(yj);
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
/*void export_residual_results(Simple_vector* RESIDUAL, size_t iter){

	FILE *arquivo = fopen("residual_results.txt", "w");

    for(size_t i = 0; i < RESIDUAL->vector_size; i++){

        fprintf(arquivo, "%d %-14.6e\n", i, RESIDUAL->vector[i]);

    }

    fclose(arquivo);

}*/
///--------------------------------------------------------------///
