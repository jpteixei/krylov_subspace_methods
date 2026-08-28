#include "linalg.h"
#include <windows.h>

int main(){

	Sparse_COO A_COO = import_sparse_matrix_from_matrix_market_file("matriz_teste.mtx");

	Sparse_CSR A_CSR = convert_coo_to_csr(&A_COO);

	A_CSR = ordering_csr_columns(&A_CSR);

	print_sparse_matrix(&A_CSR);

	Dense_matrix A_DENSE = convert_csr_to_dense(&A_CSR);

	printf("\n");

	Sparse_CSR B_CSR = convert_dense_to_csr(&A_DENSE);

	print_sparse_matrix(&B_CSR);

	return 0;
}