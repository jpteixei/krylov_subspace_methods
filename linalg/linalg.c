/*
* @file linalg.c
* @brief Library of linear algebra routines for sparse matrices and vectors
*
* Implements basic algebra operations for sparse matrices in specific data structures.
*
* @author Joao Pedro Teixeira de Quadros and Priscila Cardoso Calegari
*/
#include "linalg.h"

void matrix_times_matrix_sparse(Sparse_CSR *A_CSR, Sparse_CSR *B_CSR, Sparse_CSR *C_CSR){

    //C_CSR = A_CSR * B_CSR

    if(A_CSR->n_cols != B_CSR->n_rows){
        printf("Impossivel multiplicar com estas dimensoes");
        return;
    }

    C_CSR->n_rows = A_CSR->n_rows;
    C_CSR->n_cols = B_CSR->n_cols;
    C_CSR->row_ptrs = malloc((C_CSR->n_rows + 1) * sizeof(size_t));
    C_CSR->col_index = malloc((C_CSR->n_rows * C_CSR->n_cols) * sizeof(size_t));
    C_CSR->values= malloc((C_CSR->n_rows * C_CSR->n_cols) * sizeof(double));

	Sparse_CSC AUX_CSC = convert_csr_to_csc(B_CSR);

    C_CSR->row_ptrs[0] = 0;
    size_t nnz_total = 0;
    for(size_t row = 0; row < A_CSR->n_rows; row++){
        for(size_t column = 0; column < AUX_CSC.n_cols; column++){

            double sum = 0;

            size_t a_position = A_CSR->row_ptrs[row];
            size_t a_end = A_CSR->row_ptrs[row + 1];

            size_t aux_position = AUX_CSC.col_ptrs[column];
            size_t aux_end = AUX_CSC.col_ptrs[column + 1];

            while(a_position < a_end && aux_position < aux_end){
                size_t a_col = A_CSR->col_index[a_position];
                size_t aux_row = AUX_CSC.row_index[aux_position];

                if(a_col == aux_row){
                    sum += A_CSR->values[a_position] * AUX_CSC.values[aux_position];
                    a_position++;
                    aux_position++;
                }
                else if(a_col < aux_row){
                    a_position++;
                }
                else{
                    aux_position++;
                }
            }
            if(sum != 0){
                C_CSR->values[nnz_total] = sum;
                C_CSR->col_index[nnz_total] = column;
                nnz_total++;
            }
        }
        C_CSR->row_ptrs[row + 1] = nnz_total;
    }
    C_CSR->n_nz = nnz_total;
    C_CSR->values = realloc(C_CSR->values, nnz_total * sizeof(double));
    C_CSR->col_index = realloc(C_CSR->col_index, nnz_total * sizeof(size_t));

	free(AUX_CSC.col_ptrs);
	free(AUX_CSC.row_index);
	free(AUX_CSC.values);

}

Sparse_CSC convert_csr_to_csc(Sparse_CSR *A_CSR){

    Sparse_CSC B_CSC;

    B_CSC.n_cols = A_CSR->n_cols;
    B_CSC.n_rows = A_CSR->n_rows;
    B_CSC.n_nz = A_CSR->n_nz;
	B_CSC.row_index = malloc((A_CSR->n_nz + 1) * sizeof(size_t));
    B_CSC.col_ptrs = malloc((A_CSR->n_cols + 1) * sizeof(size_t));
    B_CSC.values = malloc((A_CSR->n_nz + 1) * sizeof(double));


    size_t *count_elements_in_column = calloc(A_CSR->n_cols, sizeof(size_t));

    for(size_t row = 0; row < A_CSR->n_rows; row++){
        for(size_t k = A_CSR->row_ptrs[row]; k < A_CSR->row_ptrs[row + 1]; k++){
            size_t column = A_CSR->col_index[k];
            count_elements_in_column[column]++;
        }
    }
    B_CSC.col_ptrs[0] = 0;
    for(size_t k = 0; k < B_CSC.n_cols; k ++){
        B_CSC.col_ptrs[k + 1] = count_elements_in_column[k] + B_CSC.col_ptrs[k];
    }
    //B_CSC->col_ptrs[B_CSC->n_cols] = B_CSC->n_nz;

    size_t *next_insert_pos = calloc(A_CSR->n_cols, sizeof(size_t));
    memcpy(next_insert_pos, B_CSC.col_ptrs, (B_CSC.n_cols + 1) * sizeof(size_t));

    for(size_t row = 0; row < A_CSR->n_rows; row++){
        for(size_t k = A_CSR->row_ptrs[row]; k < A_CSR->row_ptrs[row + 1]; k++){
            size_t column = A_CSR->col_index[k];
            B_CSC.values[next_insert_pos[column]] = A_CSR->values[k];
            B_CSC.row_index[next_insert_pos[column]] = row;
            next_insert_pos[column]++;
        }
    }

	free(count_elements_in_column);
	free(next_insert_pos);

	return B_CSC;
}

Sparse_CSR convert_csc_to_csr(Sparse_CSC *A){

	Sparse_CSR B_CSR;

	B_CSR.n_rows = A->n_rows;
	B_CSR.n_cols = A->n_cols;
	B_CSR.n_nz = A->n_nz;
	B_CSR.row_ptrs = malloc((B_CSR.n_rows + 1) * sizeof(size_t));
	B_CSR.col_index = malloc(B_CSR.n_nz * sizeof(size_t));
	B_CSR.values = malloc(B_CSR.n_nz * sizeof(double));

	size_t *count_elements_in_row = calloc(A->n_rows, sizeof(size_t));

	for (size_t i = 0; i < A->n_nz; i++){
		count_elements_in_row[A->row_index[i]]++;
	}

	B_CSR.row_ptrs[0] = 0;

	for(size_t k = 0; k < B_CSR.n_rows; k ++){
		B_CSR.row_ptrs[k + 1] = count_elements_in_row[k] + B_CSR.row_ptrs[k];
	}

	size_t *next_insert_pos = malloc(B_CSR.n_rows * sizeof(size_t));
	memcpy(next_insert_pos, B_CSR.row_ptrs, B_CSR.n_rows * sizeof(size_t));

	for (size_t col = 0; col < A->n_cols; col++) {
		for (size_t k = A->col_ptrs[col]; k < A->col_ptrs[col + 1]; k++) {
			size_t row = A->row_index[k];
			size_t pos = next_insert_pos[row];

			B_CSR.col_index[pos] = col;
			B_CSR.values[pos] = A->values[k];

			next_insert_pos[row]++;
		}
	}

	free(count_elements_in_row);
	free(next_insert_pos);
	return B_CSR;

}

Sparse_CSR convert_coo_to_csr(Sparse_COO *A_COO){

	Sparse_CSR B_CSR;

	B_CSR.n_rows = A_COO->n_rows;
	B_CSR.n_cols = A_COO->n_cols;
	B_CSR.n_nz = A_COO->n_nz;

	B_CSR.row_ptrs = malloc((B_CSR.n_rows + 1) * sizeof(size_t));
	B_CSR.col_index = malloc(B_CSR.n_nz * sizeof(size_t));
	B_CSR.values = malloc(B_CSR.n_nz * sizeof(double));

	size_t *count_elements_in_row = calloc(A_COO->n_rows, sizeof(size_t));

	for (size_t i = 0; i < A_COO->n_nz; i++){
		count_elements_in_row[A_COO->row_index[i]]++;
	}

	B_CSR.row_ptrs[0] = 0;

	for(size_t k = 0; k < B_CSR.n_rows; k ++){
		B_CSR.row_ptrs[k + 1] = count_elements_in_row[k] + B_CSR.row_ptrs[k];
	}

	size_t *next_insert_pos = malloc(B_CSR.n_rows * sizeof(size_t));
    memcpy(next_insert_pos, B_CSR.row_ptrs, B_CSR.n_rows * sizeof(size_t));

	for (size_t i = 0; i < A_COO->n_nz; i++) {
		size_t row = A_COO->row_index[i];
		size_t pos = next_insert_pos[row];
		B_CSR.col_index[pos] = A_COO->col_index[i];
		B_CSR.values[pos] = A_COO->values[i];
		next_insert_pos[row]++;
	}

	free(count_elements_in_row);
	free(next_insert_pos);

	return B_CSR;
}

Sparse_COO convert_csr_to_coo(Sparse_CSR *A_CSR){

	Sparse_COO A_COO;

	A_COO.n_rows = A_CSR->n_rows;
	A_COO.n_cols = A_CSR->n_cols;
	A_COO.n_nz = A_CSR->n_nz;

	A_COO.row_index = malloc((A_COO.n_nz + 1) * sizeof(size_t));
	A_COO.col_index = malloc((A_COO.n_nz + 1) * sizeof(size_t));
	A_COO.values = malloc((A_COO.n_nz + 1) * sizeof(double));

	size_t nz_counter = 0;

	for(size_t row = 0; row < A_CSR->n_rows; row++){
		for(size_t k = A_CSR->row_ptrs[row]; k < A_CSR->row_ptrs[row + 1]; k++){
			A_COO.row_index[nz_counter] = row;
			A_COO.col_index[nz_counter] = A_CSR->col_index[k];
			A_COO.values[nz_counter] = A_CSR->values[k];
			nz_counter++;
		}
	}

	return A_COO;
}

Sparse_CSR convert_dense_to_csr(Dense_matrix *A_DENSE){

	Sparse_CSR A_CSR;

	A_CSR.n_rows = A_DENSE->n_rows;
	A_CSR.n_cols = A_DENSE->n_cols;
	A_CSR.values = malloc((A_DENSE->n_rows * A_DENSE->n_cols) * sizeof(double));
	A_CSR.col_index = malloc((A_DENSE->n_rows * A_DENSE->n_cols) * sizeof(size_t));
	A_CSR.row_ptrs = malloc((A_DENSE->n_rows + 1) * sizeof(size_t));
	A_CSR.n_nz = 0;

	A_CSR.row_ptrs[0] = 0;

	for(size_t i = 0; i < A_DENSE->n_rows; i++){
		for(size_t j = 0; j < A_DENSE->n_cols; j++){
			if(A_DENSE->values[i * A_DENSE->n_cols + j] != 0){
				A_CSR.values[A_CSR.n_nz] = A_DENSE->values[i * A_DENSE->n_cols + j];
				A_CSR.col_index[A_CSR.n_nz] = j;
				A_CSR.n_nz++;
			}
		}
		A_CSR.row_ptrs[i + 1] = A_CSR.n_nz;
	}

	A_CSR.values = realloc(A_CSR.values, A_CSR.n_nz * sizeof(double));
	A_CSR.col_index = realloc(A_CSR.col_index, A_CSR.n_nz * sizeof(size_t));

	return A_CSR;
}

Dense_matrix convert_csr_to_dense(Sparse_CSR *A_CSR){

	Dense_matrix A_DENSE;
	A_DENSE.n_rows = A_CSR->n_rows;
	A_DENSE.n_cols = A_CSR->n_cols;
	A_DENSE.n_nz = A_CSR->n_nz;
	A_DENSE.values = calloc((A_DENSE.n_rows * A_DENSE.n_cols), sizeof(double));

	for(size_t row = 0; row < A_CSR->n_rows; row++){
        for(size_t k = A_CSR->row_ptrs[row]; k < A_CSR->row_ptrs[row + 1]; k++){
            A_DENSE.values[row * A_DENSE.n_cols + A_CSR->col_index[k]] = A_CSR->values[k];
        }
    }

	return A_DENSE;

}

Sparse_CSR ordering_csr_columns(Sparse_CSR *A_CSR){
	Sparse_CSR B_CSR;
	B_CSR.n_rows = A_CSR->n_rows;
	B_CSR.n_cols = A_CSR->n_cols;
	B_CSR.n_nz = A_CSR->n_nz;
	B_CSR.row_ptrs = malloc((B_CSR.n_rows + 1) * sizeof(size_t));
	B_CSR.col_index = malloc(B_CSR.n_nz * sizeof(size_t));
	B_CSR.values = malloc(B_CSR.n_nz * sizeof(double));

	for(size_t row = 0; row < A_CSR->n_rows; row++){

		Entry *entrys = malloc((A_CSR->row_ptrs[row + 1] - A_CSR->row_ptrs[row]) * sizeof(Entry));

		size_t count = 0;

		for(size_t k = A_CSR->row_ptrs[row]; k < A_CSR->row_ptrs[row + 1]; k++){
			entrys[count].col_index = A_CSR->col_index[k];
			entrys[count].values = A_CSR->values[k];
			count++;
		}

		qsort(entrys, count, sizeof(Entry), compare_by_col);

		B_CSR.row_ptrs[row] = A_CSR->row_ptrs[row];

		for(size_t k = 0; k < count; k++){
			B_CSR.col_index[A_CSR->row_ptrs[row] + k] = entrys[k].col_index;
			B_CSR.values[A_CSR->row_ptrs[row] + k] = entrys[k].values;
		}

		free(entrys);

	}

	B_CSR.row_ptrs[B_CSR.n_rows] = A_CSR->n_nz;

	return B_CSR;

}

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

        printf("%f \n", rhs->vector[k]);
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

Simple_vector create_aleatory_solution_vector(size_t size){

	Simple_vector SOLUTION;
	SOLUTION.vector_size = size;
	SOLUTION.vector = malloc((SOLUTION.vector_size + 1) * sizeof(double));

	for(int k = 0; k < SOLUTION.vector_size; k++){

		SOLUTION.vector[k] = 1;
		//SOLUTION.vector[k] = (double)rand() / RAND_MAX;

	}
	return SOLUTION;

}

Simple_vector create_manufactured_rhs_vector(Sparse_CSR *A_CSR, Simple_vector *X_CSR){

	Simple_vector B_CSR;
	B_CSR.vector_size = A_CSR->n_rows;
	B_CSR.vector = malloc((B_CSR.vector_size + 1) * sizeof(double));

	matrix_times_vector(A_CSR, X_CSR, &B_CSR);

	return B_CSR;
}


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

double l2norm(Simple_vector* VEC){

    double sum = 0;

    for(int k = 0; k < VEC->vector_size; k++){
        VEC->vector[k] = VEC->vector[k] * VEC->vector[k];
    }
    sum = sum_vector_elements_into_scalar(VEC);

    return sqrt(sum);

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

///Import Tools

Sparse_COO import_sparse_matrix_from_matrix_market_file(const char *filename){

	FILE *f = fopen(filename, "r"); /**< Open the .mtm file. Pointer to the file.*/
	MM_typecode matcode; /**< Variable to hold the matrix typecode.*/
	int ret_code; /**< Variable to hold return codes from Matrix Market lib functions.*/

	Sparse_COO A_COO; /**< Sparse matrix in COO format. Used to temporary storing.*/

	int M, N, nz; /**< Variables to hold the number of rows, columns and non-zero elements of the matrix. It's unsuded after assign the values to the COO structure*/

	/*
	* Check if the file was opened successfully.
	*/
	if(f == NULL){
		printf("Error opening file.\n");
		exit(1);
	}

	/*
	* Read the Matrix Market banner. If the banner cannot be read, exit with an error.
	*/
	if (mm_read_banner(f, &matcode) != 0)
    {
        printf("Could not process Matrix Market banner.\n");
        exit(1);
    }

	/*
	* Check if the matrix is a valid one for our purposes (real and sparse). If not, exit with an error.
	*/
	if (mm_is_complex(matcode) && mm_is_matrix(matcode)){
        printf("The matrix is complex.\n");
        printf("Market Market type: [%s]\n", mm_typecode_to_str(matcode));
        exit(1);
    }

	/*
	* Check if the matrix is dense. If so, exit with an error.
	*/
	if(mm_is_matrix(matcode) && mm_is_dense(matcode)){
		printf("The matrix is dense.\n");
		printf("Market Market type: [%s]\n", mm_typecode_to_str(matcode));
        exit(1);
	}

	/*
	* Read the matrix size and the number of non-zero elements. If it cannot be read, exit with an error.
	*/
	if ((ret_code = mm_read_mtx_crd_size(f, &M, &N, &nz)) != 0) {
		printf("Cannot read matrix size.\n");
		exit(1);
	}
	
	if(mm_is_symmetric(matcode)){

		A_COO.n_rows = (size_t) M;
		A_COO.n_cols = (size_t) N;
		A_COO.n_nz = (size_t) nz;

		A_COO.row_index = (size_t *) malloc(2 * A_COO.n_nz * sizeof(size_t));
		A_COO.col_index = (size_t *) malloc(2 * A_COO.n_nz * sizeof(size_t));
		A_COO.values = (double *) malloc(2 * A_COO.n_nz * sizeof(double));

		size_t index = 0;
		for(int k = 0; k < A_COO.n_nz; k++){
			int row, col;
			double value;
			fscanf(f, "%d %d %lf\n", &row, &col, &value);

			A_COO.row_index[index] = (size_t) row - 1; // Adjusting for 0-based indexing
			A_COO.col_index[index] = (size_t) col - 1; // Adjusting for
			A_COO.values[index] = value;

			index++;

			if(row != col){
				A_COO.row_index[index] = (size_t) col - 1; // Adjusting for 0-based indexing
				A_COO.col_index[index] = (size_t) row - 1; // Adjusting for
				A_COO.values[index] = value;
				index++;
			}
		}

		A_COO.n_nz = index;
		A_COO.row_index = (size_t *) realloc(A_COO.row_index, A_COO.n_nz * sizeof(size_t));
		A_COO.col_index = (size_t *) realloc(A_COO.col_index, A_COO.n_nz * sizeof(size_t));
		A_COO.values = (double *) realloc(A_COO.values, A_COO.n_nz * sizeof(double));
		fclose(f);
		return A_COO;
	}
	/*
	* Assign the read values to the COO structures.
	*/
	A_COO.n_rows = (size_t) M;
	A_COO.n_cols = (size_t) N;
	A_COO.n_nz = (size_t) nz;


	/*
	* Allocate memory for the COO structure arrays.
	*/
	A_COO.row_index = (size_t *) malloc(A_COO.n_nz * sizeof(size_t));
	A_COO.col_index = (size_t *) malloc(A_COO.n_nz * sizeof(size_t));
	A_COO.values = (double *) malloc(A_COO.n_nz * sizeof(double));

	/*
	* Read the matrix entries from the file and store them in the COO structure.
	*/
	for(int k = 0; k < A_COO.n_nz; k++){
		int row, col;
		double value;
		fscanf(f, "%d %d %lf\n", &row, &col, &value);

		A_COO.row_index[k] = (size_t) row - 1; // Adjusting for 0-based indexing
		A_COO.col_index[k] = (size_t) col - 1; // Adjusting for
		A_COO.values[k] = value;
	}

	fclose(f);
	return A_COO;
}

Simple_vector import_rhs_from_matrix_market_file(const char *filename) {
    FILE *f = fopen(filename, "r");
    MM_typecode matcode;
    int ret_code;

    Simple_vector RHS;
    int M, N;

    if (f == NULL) {
        printf("Error opening file.\n");
        exit(1);
    }

    // Lê o banner
    if (mm_read_banner(f, &matcode) != 0) {
        printf("Could not process Matrix Market banner.\n");
        exit(1);
    }

    // Verifica tipo
    if (!mm_is_array(matcode) || !mm_is_real(matcode)) {
        printf("The rhs is not in array format or is not real.\n");
        exit(1);
    }

    // Lê dimensões (array -> só M e N)
    if ((ret_code = mm_read_mtx_array_size(f, &M, &N)) != 0) {
        printf("Cannot read matrix size.\n");
        exit(1);
    }

    // Espera-se que o RHS seja um vetor (N = 1 normalmente)
    if (N != 1) {
        printf("Error: RHS should be a column vector, but N = %d.\n", N);
        exit(1);
    }

    RHS.vector_size = (size_t) M;
    RHS.vector = (double *) malloc(RHS.vector_size * sizeof(double));
    if (RHS.vector == NULL) {
        printf("Memory allocation failed.\n");
        exit(1);
    }

    // Lê os valores (ordem de coluna no formato array)
    for (int k = 0; k < M; k++) {
        if (fscanf(f, "%lf", &RHS.vector[k]) != 1) {
            printf("Error reading value at position %d.\n", k);
            exit(1);
        }
    }

    fclose(f);
    return RHS;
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

int compare_by_col(const void *a, const void *b) {
    const Entry *ea = (const Entry *)a;
    const Entry *eb = (const Entry *)b;

    if (ea->col_index < eb->col_index) return -1;
    if (ea->col_index > eb->col_index) return 1;
    return 0;
}

///--------------------------------------------------------------///
/// Solvers

void steepest_descent(Sparse_CSR *A_CSR, Simple_vector *X_VECTOR, Simple_vector *B_VECTOR, Simple_vector *ANALYTICAL_SOLUTION_VECTOR, size_t max_iter, double tol){

	Simple_vector R_VECTOR;
    Simple_vector AUX_AX_VECTOR;
    Simple_vector AUX_R_VECTOR;
    Simple_vector AUX_AR_VECTOR;
    Simple_vector AUX_R_AR_VECTOR;

	///--------------------------------------------------------------///
	///	 Residual Export (temporary)

	Simple_vector RESIDUAL_VECTOR;
	RESIDUAL_VECTOR.vector = malloc((max_iter + 1) * sizeof(double));

	///--------------------------------------------------------------///

	innitialize_vector_with_zero(&R_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&AUX_AX_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&AUX_R_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&AUX_AR_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&AUX_R_AR_VECTOR, A_CSR->n_rows);

	double s = 0, R_times_R = 0, R_times_AR = 0;
    int k = 0;
	double residuo;

	clock_t start_time = clock();
	double elapsed_time;

    while(k < max_iter){
        matrix_times_vector(A_CSR, X_VECTOR, &AUX_AX_VECTOR);
        sub_vector(B_VECTOR, &AUX_AX_VECTOR, &R_VECTOR);

        vector_times_vector(&R_VECTOR, &R_VECTOR, &AUX_R_VECTOR);
        R_times_R = sum_vector_elements_into_scalar(&AUX_R_VECTOR);
        matrix_times_vector(A_CSR, &R_VECTOR, &AUX_AR_VECTOR);
        vector_times_vector(&R_VECTOR, &AUX_AR_VECTOR, &AUX_R_AR_VECTOR);
        R_times_AR = sum_vector_elements_into_scalar(&AUX_R_AR_VECTOR);

        s = R_times_R / R_times_AR;

        scalar_times_vector(&R_VECTOR, s, &AUX_R_VECTOR);

        add_vector(X_VECTOR, &AUX_R_VECTOR, X_VECTOR);

        residuo = max_abs_in_vector(&R_VECTOR);
		RESIDUAL_VECTOR.vector[k] = residuo;
		
        if(residuo < tol){
			k++;
            break;
        }
        k++;
    }

	clock_t end_time = clock();
    elapsed_time = (double)(end_time - start_time) / CLOCKS_PER_SEC;
    printf("Tempo de execucao: %f segundos\n", elapsed_time);

	///--------------------------------------------------------------///
	///	 Residual Export (temporary)
	RESIDUAL_VECTOR.n_nz = 0;
	RESIDUAL_VECTOR.vector_size = k;
	RESIDUAL_VECTOR.vector = realloc(RESIDUAL_VECTOR.vector,(k + 1) * sizeof(double));
	export_residual_results(&RESIDUAL_VECTOR);
	///--------------------------------------------------------------///

	printf("%residuo = %5e\n", residuo);

    printf("Numero de iteracoes: %d\n", k);
    double l2norm = compute_vectorial_l2norm(ANALYTICAL_SOLUTION_VECTOR, X_VECTOR);
    double l1norm = compute_vectorial_infnorm(ANALYTICAL_SOLUTION_VECTOR, X_VECTOR);
    printf("L2NORM: %5e\n", l2norm);
    printf("INFNORM: %5e\n", l1norm);

	///Export results
    export_vector_in_txt(X_VECTOR, "solution_vector.txt");
	export_vector_in_txt(ANALYTICAL_SOLUTION_VECTOR, "analytical_solution_vector.txt");
	export_vector_in_txt(B_VECTOR, "rhs_vector.txt");
	
	free_vector(&RESIDUAL_VECTOR);
	free_vector(&R_VECTOR);
	free_vector(&AUX_AX_VECTOR);
	free_vector(&AUX_R_VECTOR);
	free_vector(&AUX_AR_VECTOR);
	free_vector(&AUX_R_AR_VECTOR);		


}

void cg(Sparse_CSR *A_CSR, Simple_vector *X_VECTOR, Simple_vector *B_VECTOR, Simple_vector *ANALYTICAL_SOLUTION_VECTOR, size_t max_iter, double tol){

	Simple_vector R_VECTOR;
	Simple_vector AUX_R_VECTOR;
	Simple_vector AUX_R_OLD_VECTOR;
	Simple_vector P_VECTOR;
	Simple_vector AUX_AP_VECTOR;
	Simple_vector AUX_APP_VECTOR;
	Simple_vector AUX_ALPHA_P_VECTOR;
	Simple_vector AUX_ALPHA_AP_VECTOR;
	Simple_vector AUX_BETA_P_VECTOR;

	///--------------------------------------------------------------///
	///	 Residual Export (temporary)

	Simple_vector RESIDUAL_VECTOR;
	RESIDUAL_VECTOR.vector = malloc((max_iter + 1) * sizeof(double));

	///--------------------------------------------------------------///

	innitialize_vector_with_zero(&R_VECTOR, A_CSR->n_rows);
	innitialize_vector_with_zero(&AUX_R_VECTOR, A_CSR->n_rows);
	innitialize_vector_with_zero(&AUX_R_OLD_VECTOR, A_CSR->n_rows);
	innitialize_vector_with_zero(&P_VECTOR, A_CSR->n_rows);
	innitialize_vector_with_zero(&AUX_AP_VECTOR, A_CSR->n_rows);
	innitialize_vector_with_zero(&AUX_APP_VECTOR, A_CSR->n_rows);
	innitialize_vector_with_zero(&AUX_ALPHA_P_VECTOR, A_CSR->n_rows);
	innitialize_vector_with_zero(&AUX_ALPHA_AP_VECTOR, A_CSR->n_rows);
	innitialize_vector_with_zero(&AUX_BETA_P_VECTOR, A_CSR->n_rows);

	matrix_times_vector(A_CSR, X_VECTOR, &AUX_R_VECTOR); //AUX_AX_VECTOR = A*X

	sub_vector(B_VECTOR, &AUX_R_VECTOR, &R_VECTOR); //R0 = b - AUX_AX_VECTOR
	erase_vector(&AUX_R_VECTOR);

	copy_vector(&R_VECTOR, &P_VECTOR); //P0 = R0

	double alpha = 0, beta = 0, rold = 0, rnew = 0, aux_1, aux_2, residuo;

	clock_t start_time = clock();
	double elapsed_time;

	int k = 0;
	while(k < max_iter){
		
		vector_times_vector(&R_VECTOR, &R_VECTOR, &AUX_R_OLD_VECTOR); //R*R
		rold = sum_vector_elements_into_scalar(&AUX_R_OLD_VECTOR); // <R,R>
		matrix_times_vector(A_CSR, &P_VECTOR, &AUX_AP_VECTOR); //A*P
		vector_times_vector(&AUX_AP_VECTOR, &P_VECTOR, &AUX_APP_VECTOR); //A*P,P
		aux_1 = sum_vector_elements_into_scalar(&AUX_APP_VECTOR); // <A*P,P>
		alpha = rold / aux_1; // <R,R> / <A*P,P>
		scalar_times_vector(&P_VECTOR, alpha, &AUX_ALPHA_P_VECTOR); // alpha * P
		add_vector(X_VECTOR, &AUX_ALPHA_P_VECTOR, X_VECTOR); // X = X + alpha * P
		scalar_times_vector(&AUX_AP_VECTOR, alpha, &AUX_ALPHA_AP_VECTOR); // alpha * A*P
		sub_vector(&R_VECTOR, &AUX_ALPHA_AP_VECTOR, &R_VECTOR); // R = R - alpha * A*P
		vector_times_vector(&R_VECTOR, &R_VECTOR, &AUX_R_VECTOR); // R*R
		rnew = sum_vector_elements_into_scalar(&AUX_R_VECTOR); // <R,R>
		beta = rnew / rold; // <R_new,R_new> / <R_old,R_old>
		scalar_times_vector(&P_VECTOR, beta, &AUX_BETA_P_VECTOR); // beta * P
		add_vector(&R_VECTOR, &AUX_BETA_P_VECTOR, &P_VECTOR); // P = R + beta * P
		
		residuo = fabs(max_abs_in_vector(&R_VECTOR));
		RESIDUAL_VECTOR.vector[k] = residuo;

        if(residuo < tol){
			k++;
            break;
        }
		k++;
    }


	
	double end_time = clock();
	elapsed_time = (double)(end_time - start_time) / CLOCKS_PER_SEC;
    printf("Tempo de execucao: %f segundos\n", elapsed_time);

	///--------------------------------------------------------------///
	///	 Residual Export (temporary)
	RESIDUAL_VECTOR.n_nz = 0;
	RESIDUAL_VECTOR.vector_size = k;
	RESIDUAL_VECTOR.vector = realloc(RESIDUAL_VECTOR.vector,(k + 1) * sizeof(double));
	export_residual_results(&RESIDUAL_VECTOR);
	///--------------------------------------------------------------///
	printf("%residuo = %5e\n", residuo);
    /// First Free Memory

	///Error Analysis
    printf("Numero de iteracoes: %d\n", k);
    double l2norm = compute_vectorial_l2norm(ANALYTICAL_SOLUTION_VECTOR, X_VECTOR);
    double l1norm = compute_vectorial_infnorm(ANALYTICAL_SOLUTION_VECTOR, X_VECTOR);
    printf("L2NORM: %5e\n", l2norm);
    printf("INFNORM: %5e\n", l1norm);

    ///Export results
    export_vector_in_txt(X_VECTOR, "solution_vector.txt");
	export_vector_in_txt(ANALYTICAL_SOLUTION_VECTOR, "analytical_solution_vector.txt");
	export_vector_in_txt(B_VECTOR, "rhs_vector.txt");

	free_vector(&RESIDUAL_VECTOR);
	free_vector(&R_VECTOR);
	free_vector(&AUX_R_VECTOR);
	free_vector(&AUX_R_OLD_VECTOR);
	free_vector(&P_VECTOR);
	free_vector(&AUX_AP_VECTOR);
	free_vector(&AUX_APP_VECTOR);
	free_vector(&AUX_ALPHA_P_VECTOR);
	free_vector(&AUX_ALPHA_AP_VECTOR);
	free_vector(&AUX_BETA_P_VECTOR);

}

void cgs(Sparse_CSR *A_CSR, Simple_vector *X_VECTOR, Simple_vector *B_VECTOR, Simple_vector *ANALYTICAL_SOLUTION_VECTOR, size_t max_iter, double tol){
	
	Simple_vector R_VECTOR;
    Simple_vector R_SHADOW_VECTOR;
    Simple_vector LAST_R_VECTOR;
    Simple_vector P_VECTOR;
    Simple_vector U_VECTOR;
    Simple_vector Q_VECTOR;
    Simple_vector AUX1_VECTOR;
    Simple_vector AUX2_VECTOR;
    Simple_vector AUX3_VECTOR;


	///--------------------------------------------------------------///
	///	 Residual Export (temporary)

	Simple_vector RESIDUAL_VECTOR;
	RESIDUAL_VECTOR.vector = malloc((max_iter + 1) * sizeof(double));

	///--------------------------------------------------------------///

	innitialize_vector_with_zero(&R_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&R_SHADOW_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&LAST_R_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&P_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&U_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&Q_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&AUX1_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&AUX2_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&AUX3_VECTOR, A_CSR->n_rows);

	double alpha = 0, beta = 0, aux1 = 0, aux2 = 0, aux3 = 0;

	double residuo;

    matrix_times_vector(A_CSR, X_VECTOR, &AUX1_VECTOR); //AUX_AX_VECTOR = A*X

    sub_vector(B_VECTOR, &AUX1_VECTOR, &R_VECTOR); //R0 = b - AUX_AX_VECTOR
    erase_vector(&AUX1_VECTOR);

    copy_vector(&R_VECTOR, &P_VECTOR); //P0 = R0
    copy_vector(&R_VECTOR, &U_VECTOR); //U0 = R0
    copy_vector(&R_VECTOR, &R_SHADOW_VECTOR);

	int k = 0;

	clock_t start_time = clock();
	double elapsed_time;

	while(k < max_iter){
        vector_times_vector(&R_VECTOR, &R_SHADOW_VECTOR, &AUX1_VECTOR); // R,R_0
        aux1 = sum_vector_elements_into_scalar(&AUX1_VECTOR); // <R,R_0>
        erase_vector(&AUX1_VECTOR);

        matrix_times_vector(A_CSR, &P_VECTOR, &AUX1_VECTOR); // A*p
        vector_times_vector(&AUX1_VECTOR, &R_SHADOW_VECTOR,&AUX2_VECTOR); // A*p,R_0
        aux2 = sum_vector_elements_into_scalar(&AUX2_VECTOR); // <A*p,R_0>
        //erase_vector(&AUX1_VECTOR);
        erase_vector(&AUX2_VECTOR);
		if(fabs(aux2) < 1e-30){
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
        add_vector(X_VECTOR, &AUX1_VECTOR, X_VECTOR); // X = X + alpha*(U + Q)
        erase_vector(&AUX1_VECTOR);

        add_vector(&U_VECTOR, &Q_VECTOR, &AUX1_VECTOR); // U + Q
        matrix_times_vector(A_CSR, &AUX1_VECTOR, &AUX2_VECTOR); // A*(U + Q)
        scalar_times_vector(&AUX2_VECTOR, alpha, &AUX2_VECTOR); // alpha*A*(U + Q)
        copy_vector(&R_VECTOR, &LAST_R_VECTOR); // Guarda R anterior
        sub_vector(&R_VECTOR, &AUX2_VECTOR, &R_VECTOR); // R = R - alpha*A*(U + Q)
        //print_vector(&R_VECTOR);
        //printf("\n");

        residuo = fabs(max_abs_in_vector(&R_VECTOR));
		RESIDUAL_VECTOR.vector[k] = residuo;

        if(residuo < tol){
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

	clock_t end_time = clock();
	elapsed_time = (double)(end_time - start_time) / CLOCKS_PER_SEC;
    printf("Tempo de execucao: %f segundos\n", elapsed_time);

	///--------------------------------------------------------------///
	///	 Residual Export (temporary)
	RESIDUAL_VECTOR.n_nz = 0;
	RESIDUAL_VECTOR.vector_size = k;
	RESIDUAL_VECTOR.vector = realloc(RESIDUAL_VECTOR.vector,(k + 1) * sizeof(double));
	export_residual_results(&RESIDUAL_VECTOR);
	///--------------------------------------------------------------///

	printf("%residuo = %5e\n", residuo);

    ///Error Analysis
    printf("Numero de iteracoes: %d\n", k);
    double l2norm = compute_vectorial_l2norm(ANALYTICAL_SOLUTION_VECTOR, X_VECTOR);
    double l1norm = compute_vectorial_infnorm(ANALYTICAL_SOLUTION_VECTOR, X_VECTOR);
    printf("L2NORM: %5e\n", l2norm);
    printf("INFNORM: %5e\n", l1norm);

    ///Export results
    export_vector_in_txt(X_VECTOR, "solution_vector.txt");
	export_vector_in_txt(ANALYTICAL_SOLUTION_VECTOR, "analytical_solution_vector.txt");
	export_vector_in_txt(B_VECTOR, "rhs_vector.txt");

}

void bicgstab(Sparse_CSR *A_CSR, Simple_vector *X_VECTOR, Simple_vector *B_VECTOR, Simple_vector *ANALYTICAL_SOLUTION_VECTOR, size_t max_iter, double tol){
	Simple_vector R_VECTOR;
    Simple_vector R_SHADOW_VECTOR;
    Simple_vector LAST_R_VECTOR;
    Simple_vector P_VECTOR;
    Simple_vector S_VECTOR;

	Simple_vector RESIDUAL_VECTOR;
	RESIDUAL_VECTOR.vector = malloc((max_iter + 1) * sizeof(double));

	Simple_vector AUX1_VECTOR;
    Simple_vector AUX2_VECTOR;
    Simple_vector AUX3_VECTOR;

    innitialize_vector_with_zero(&R_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&R_SHADOW_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&LAST_R_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&P_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&S_VECTOR, A_CSR->n_rows);

    innitialize_vector_with_zero(&AUX1_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&AUX2_VECTOR, A_CSR->n_rows);
    innitialize_vector_with_zero(&AUX3_VECTOR, A_CSR->n_rows);

	matrix_times_vector(A_CSR, X_VECTOR, &AUX1_VECTOR);
    sub_vector(B_VECTOR, &AUX1_VECTOR, &R_VECTOR);
    erase_vector(&AUX1_VECTOR);

    copy_vector(&R_VECTOR, &R_SHADOW_VECTOR); //R* = R
    copy_vector(&R_VECTOR, &P_VECTOR);  //P = R

	matrix_times_vector(A_CSR, X_VECTOR, &AUX1_VECTOR);
    sub_vector(B_VECTOR, &AUX1_VECTOR, &R_VECTOR);
    erase_vector(&AUX1_VECTOR);

    copy_vector(&R_VECTOR, &R_SHADOW_VECTOR); //R* = R
    copy_vector(&R_VECTOR, &P_VECTOR);  //P = R

    double alpha = 0, omega = 0, beta = 0;
    double aux1 = 0, aux2 = 0;

	double residuo = 1000;

    int k = 0;

	clock_t start_time = clock();
	double elapsed_time;

	while(k < max_iter){
        vector_times_vector(&R_VECTOR, &R_SHADOW_VECTOR, &AUX1_VECTOR); //AUX1 = R * R*
        aux1 = sum_vector_elements_into_scalar(&AUX1_VECTOR);   //aux1 = sum_all_elements(R * R*)
        erase_vector(&AUX1_VECTOR);

        matrix_times_vector(A_CSR, &P_VECTOR, &AUX1_VECTOR); //AUX1 = A_CSR * P_VECTOR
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

        matrix_times_vector(A_CSR, &S_VECTOR, &AUX1_VECTOR); //AUX1 = A_CSR * S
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

        add_vector(X_VECTOR, &AUX1_VECTOR, X_VECTOR); //X = X + alpha * P
        add_vector(X_VECTOR, &AUX2_VECTOR, X_VECTOR); //X = X + omega * S
        erase_vector(&AUX1_VECTOR);
        erase_vector(&AUX2_VECTOR);

        copy_vector(&R_VECTOR, &LAST_R_VECTOR); //LAST_R = R

        matrix_times_vector(A_CSR, &S_VECTOR, &AUX1_VECTOR); // AUX1 = A_CSR * S
        scalar_times_vector(&AUX1_VECTOR, omega, &AUX1_VECTOR); //AUX1 = omega * (A_CSR * S)
        sub_vector(&S_VECTOR, &AUX1_VECTOR, &R_VECTOR); // R = S - omega * (A_CSR * S)
        erase_vector(&AUX1_VECTOR);

        residuo = fabs(max_abs_in_vector(&R_VECTOR));
		RESIDUAL_VECTOR.vector[k] = residuo;
        if(residuo < tol){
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

        matrix_times_vector(A_CSR, &P_VECTOR, &AUX1_VECTOR); //AUX1 = A_CSR * P
        scalar_times_vector(&AUX1_VECTOR, omega, &AUX1_VECTOR); //AUX1 = omega * A_CSR * P
        sub_vector(&P_VECTOR, &AUX1_VECTOR, &AUX2_VECTOR); //AUX2 = P - (omega * A_CSR * P)
        scalar_times_vector(&AUX2_VECTOR, beta, &AUX2_VECTOR); //AUX2 = beta * (P - (omega * A_CSR * P))

        add_vector(&R_VECTOR, &AUX2_VECTOR, &P_VECTOR); //P = R + beta * (P - (omega * A_CSR * P))
        erase_vector(&AUX1_VECTOR);
        erase_vector(&AUX2_VECTOR);


        k++;
    }
	double end_time = clock();
	elapsed_time = (double)(end_time - start_time) / CLOCKS_PER_SEC;
    printf("Tempo de execucao: %f segundos\n", elapsed_time);
    printf("Residuo = %5e\n", residuo);

	///--------------------------------------------------------------///
	///	 Residual Export (temporary)
	RESIDUAL_VECTOR.n_nz = 0;
	RESIDUAL_VECTOR.vector_size = k;
	RESIDUAL_VECTOR.vector = realloc(RESIDUAL_VECTOR.vector,(k + 1) * sizeof(double));
	export_residual_results(&RESIDUAL_VECTOR);
	///--------------------------------------------------------------///

	printf("Numero de iteracoes: %d\n", k);
    double l2norm = compute_vectorial_l2norm(ANALYTICAL_SOLUTION_VECTOR, X_VECTOR);
    double infnorm = compute_vectorial_infnorm(ANALYTICAL_SOLUTION_VECTOR, X_VECTOR);
    printf("L2NORM: %5e\n", l2norm);
    printf("INFNORM: %5e\n", infnorm);

	export_vector_in_txt(&R_VECTOR, "r_vector.txt");
	export_vector_in_txt(X_VECTOR, "solution_vector.txt");
	export_vector_in_txt(ANALYTICAL_SOLUTION_VECTOR, "analytical_solution_vector.txt");
	export_vector_in_txt(B_VECTOR, "rhs_vector.txt");

}
void project_out_null_space(Simple_vector *V) { 
    double sum = 0.0;
    for (size_t i = 0; i < V->vector_size; i++) {
        sum += V->vector[i];
    }
    double mean = sum / (double)(V->vector_size);
    for (size_t i = 0; i < V->vector_size; i++) {
        V->vector[i] -= mean;
    }
}

///--------------------------------------------------------------///

void export_residual_results(Simple_vector* RESIDUAL){

	FILE *arquivo = fopen("residual_results.txt", "w");

    for(size_t i = 0; i < RESIDUAL->vector_size; i++){

        fprintf(arquivo, "%d %-14.6e\n", i, RESIDUAL->vector[i]);

    }

    fclose(arquivo);

}