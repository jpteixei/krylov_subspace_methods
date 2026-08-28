/*
* @file linalg.h
* @brief Header file for Linalg library.
*
* Declares data structures and function prototypes for linear algebra operations of linalg.c
*
* @author Joao Pedro Teixeira de Quadros and Priscila Cardoso Calegari
*/
#ifndef LINALG_H_INCLUDED
#define LINALG_H_INCLUDED

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include "mmio.h"

#define PI 3.14159265358979323846

///--------------------------------------------------------------///
/// Data Structures
typedef struct{

    size_t n_rows; //number of rows
    size_t n_cols; // number of columns
    size_t n_nz; //number of non-zero elements
    size_t *row_ptrs; // row pointer -> último elemento é o nnz
    size_t *col_index; // columns index
    double *values;

}Sparse_CSR;

typedef struct{

    size_t n_rows; //number of rows
    size_t n_cols; // number of columns
    size_t n_nz; //number of non-zero elements
    size_t *col_ptrs; // col pointer -> último elemento é o nnz
    size_t *row_index; // row index
    double *values;

}Sparse_CSC;

typedef struct {
	size_t n_rows;
	size_t n_cols;
	size_t n_nz;
	size_t *col_index;
	size_t *row_index;
	double *values;
}Sparse_COO;

typedef struct {
    size_t n_rows;
    size_t n_cols;
    size_t n_nz;
    double *values;
}Dense_matrix;

typedef struct {

    size_t col_index;
    double values;

}Entry;

typedef struct {

    double* vector;
    size_t vector_size;
    size_t n_nz;

}Simple_vector;

///--------------------------------------------------------------///
/// Convertion Routines

Sparse_CSC convert_csr_to_csc(Sparse_CSR *);
Sparse_CSR convert_csc_to_csr(Sparse_CSC *);
Sparse_CSR convert_coo_to_csr(Sparse_COO *);
Sparse_COO convert_csr_to_coo(Sparse_CSR *);
Sparse_CSR convert_dense_to_csr(Dense_matrix *);
Dense_matrix convert_csr_to_dense(Sparse_CSR *);

Sparse_CSR ordering_csr_columns(Sparse_CSR *);
///--------------------------------------------------------------///
/// Algebraic operations

void matrix_times_matrix_sparse(Sparse_CSR *, Sparse_CSR *, Sparse_CSR *);
void add_sparse_matrix(const Sparse_CSR *, const Sparse_CSR *, Sparse_CSR *);
void sub_sparse_matrix(const Sparse_CSR *, const Sparse_CSR *, Sparse_CSR *);
void add_vector(const Simple_vector *, const Simple_vector *, Simple_vector *);
void sub_vector(const Simple_vector *, const Simple_vector *, Simple_vector *);
void matrix_times_vector(Sparse_CSR*, Simple_vector* , Simple_vector* );
void vector_times_vector(Simple_vector*, Simple_vector*, Simple_vector*);
void transpose_matrix(Sparse_CSR*, Sparse_CSR*);
void scalar_times_vector(Simple_vector*, double, Simple_vector*);
double sum_vector_elements_into_scalar(Simple_vector*);
///--------------------------------------------------------------///
/// Vector and Matrix management routines
Simple_vector create_aleatory_solution_vector(size_t);
Simple_vector create_manufactured_rhs_vector(Sparse_CSR *, Simple_vector *);
void innitialize_vector_with_zero(Simple_vector* vector, size_t number_zeros);
void create_identity_matrix(Sparse_CSR *, size_t number_rows);
void erase_vector(Simple_vector *);
void copy_vector(Simple_vector *, Simple_vector *);
///--------------------------------------------------------------///
///Erro analysis routines
double compute_vectorial_l2norm(Simple_vector *, Simple_vector *);
double compute_vectorial_infnorm(Simple_vector *, Simple_vector *);
double l2norm(Simple_vector *);
double max_abs_in_vector(Simple_vector *);
///--------------------------------------------------------------///
///I/O Routines
void print_sparse_matrix(Sparse_CSR *);
void print_vector(const Simple_vector *);
void export_vector_in_txt(Simple_vector *, const char *);
void export_matrix_in_csr_format_txt(Sparse_CSR *, const char *);
void export_matrix_txt(Sparse_CSR *, const char *);
void export_residual_results(Simple_vector*);
///--------------------------------------------------------------///
///Import tools
Sparse_COO import_sparse_matrix_from_matrix_market_file(const char *filename);
Simple_vector import_rhs_from_matrix_market_file(const char *filename);
///--------------------------------------------------------------///
///Memory Management
void free_CSR(Sparse_CSR *);
void free_vector(Simple_vector *);
///--------------------------------------------------------------///
///Auxiliary functions
int compare_by_col(const void *a, const void *b);
///--------------------------------------------------------------///
/// Solvers
void steepest_descent(Sparse_CSR *, Simple_vector *, Simple_vector *, Simple_vector *,size_t, double);
void cg(Sparse_CSR *, Simple_vector *, Simple_vector *, Simple_vector *,size_t, double);
void cg(Sparse_CSR *, Simple_vector *, Simple_vector *, Simple_vector *,size_t, double);
void cgs(Sparse_CSR *, Simple_vector *, Simple_vector *, Simple_vector *,size_t, double);
void bicgstab(Sparse_CSR *, Simple_vector *, Simple_vector *, Simple_vector *,size_t, double);
void project_out_null_space(Simple_vector *V);
///--------------------------------------------------------------///
#endif // LINALG_H_INCLUDED
