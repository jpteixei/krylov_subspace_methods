#include "linalg.h"

#ifndef nx
#define nx 64
#endif
#ifndef ny
#define ny 64
#endif

#define ax 0
#define bx 1
#define ay 0
#define by 1

/// Neumann problem prototypes
Dense_matrix neumann_poisson_problem(size_t rows, size_t cols);
Simple_vector rhs_neumann_vector(size_t rows, size_t cols, double dx, double dy);
Simple_vector analytical_solution_vector(size_t rows, size_t cols, double dx, double dy);
void numerical_neumann_fix_solution(Simple_vector *numerical_vec, size_t rows, size_t cols);
Simple_vector kernel_basis(size_t rows, size_t cols);

/// Specific functions for the Neumann problem
double analytical_solution(double xi, double yj);
double rhs_function(double xi, double yj);
double dx_boundary_condition(double xi, double yj);
double dy_boundary_condition(double xi, double yj);
double sum_of_all_elemtns_in_vector(Simple_vector *vec);
void normalize_vector(Simple_vector *vec);


int main(){

	double dx = ((double)(bx - ax) / (double)(nx));
	double dy = ((double)(by - ay) / (double)(ny));

	Dense_matrix A_DENSE = neumann_poisson_problem(nx + 1, ny + 1);
	Sparse_CSR A_CSR = convert_dense_to_csr(&A_DENSE);
	Simple_vector rhs_vec = rhs_neumann_vector(nx + 1, ny + 1, dx, dy);
	Simple_vector analytical_vec = analytical_solution_vector(nx + 1, ny + 1, dx, dy);
	double rhs_sum = sum_of_all_elemtns_in_vector(&rhs_vec);
	printf("RHS SUM: %5e\n", rhs_sum);
	
	export_vector_in_txt(&rhs_vec, "rhs.txt");
	export_vector_in_txt(&analytical_vec, "analitica.txt");
	export_matrix_in_csr_format_txt(&A_CSR, "matriz.txt");

	Simple_vector numerical_vec;
	innitialize_vector_with_zero(&numerical_vec, rhs_vec.vector_size);

	double lambda, aux1, aux2;

	Simple_vector kernel_vec = kernel_basis(nx + 1, ny + 1);
	Simple_vector AUX1_VECTOR, AUX2_VECTOR;
	printf("oi\n");
	innitialize_vector_with_zero(&AUX1_VECTOR, kernel_vec.vector_size);
	innitialize_vector_with_zero(&AUX2_VECTOR, kernel_vec.vector_size);
	vector_times_vector(&kernel_vec, &rhs_vec, &AUX1_VECTOR);
	aux1 = sum_vector_elements_into_scalar(&AUX1_VECTOR);
	erase_vector(&AUX1_VECTOR);
	vector_times_vector(&kernel_vec, &kernel_vec, &AUX2_VECTOR);
	aux2 = sum_vector_elements_into_scalar(&AUX2_VECTOR);
	erase_vector(&AUX2_VECTOR);
	free_vector(&AUX2_VECTOR);
	lambda = aux1 / aux2;
	printf("LAMBDA: %5e\n", lambda);
	scalar_times_vector(&kernel_vec, lambda, &AUX1_VECTOR);
	sub_vector(&rhs_vec, &AUX1_VECTOR, &rhs_vec);



	bicgstab(&A_CSR, &numerical_vec, &rhs_vec, &analytical_vec, 5000, 1e-15);
	numerical_neumann_fix_solution(&numerical_vec, nx + 1, ny + 1);
	export_vector_in_txt(&numerical_vec, "numerica.txt");

	double l2norm = compute_vectorial_l2norm(&analytical_vec, &numerical_vec);
	l2norm = l2norm * sqrt(dx * dy);
	double infnorm = compute_vectorial_infnorm(&analytical_vec, &numerical_vec);
	printf("L2NORM: %5e\n", l2norm);
	printf("INFNORM: %5e\n", infnorm);

	return 0;
}

Dense_matrix neumann_poisson_problem(size_t rows, size_t cols){
	Dense_matrix A_DENSE;
	size_t N = rows * cols;
	A_DENSE.n_rows = N;
	A_DENSE.n_cols = N;
	A_DENSE.n_nz = 0;
	A_DENSE.values = calloc(N * N, sizeof(double));

	// lower-left node
	A_DENSE.values[0 * N + (0 * cols + 0)] = 4;
	A_DENSE.values[0 * N + (0 * cols + 1)] = -2;
	A_DENSE.values[0 * N + (1 * cols + 0)] = -2;
	A_DENSE.n_nz += 3;

	//lower-right node

	A_DENSE.values[nx * N + (0 * cols + nx )] = 4;
	A_DENSE.values[nx * N + (0 * cols + nx - 1)] = -2;
	A_DENSE.values[nx * N + (1 * cols + nx)] = -2;
	A_DENSE.n_nz += 3;

	//upper-left node

	A_DENSE.values[(N - cols) * N + (ny * cols + 0)] = 4;
	A_DENSE.values[(N - cols) * N + (ny * cols + 1)] = -2;
	A_DENSE.values[(N - cols) * N + ((ny-1) * cols + 0)] = -2;
	A_DENSE.n_nz += 3;

	//upper-right node

	A_DENSE.values[(N - 1) * N + (ny * cols + nx)] = 4;
	A_DENSE.values[(N - 1) * N + (ny * cols + nx - 1)] = -2;
	A_DENSE.values[(N - 1) * N + ((ny-1) * cols + nx)] = -2;
	A_DENSE.n_nz += 3;

	// lower and upper nodes
	size_t count_up = N - nx;
	size_t count_down = 1;
	for(int i = 1; i < (nx); i++){
		A_DENSE.values[count_down * N + (0 * cols + i)] = 4;
		A_DENSE.values[count_down * N + (0 * cols + i - 1)] = -1;
		A_DENSE.values[count_down * N + (0 * cols + i + 1)] = -1;
		A_DENSE.values[count_down * N + (1 * cols + i)] = -2;
		A_DENSE.n_nz += 4;
		count_down++;

		A_DENSE.values[count_up * N + (ny * cols + i)] = 4;
		A_DENSE.values[count_up * N + (ny * cols + i - 1)] = -1;
		A_DENSE.values[count_up * N + (ny * cols + i + 1)] = -1;
		A_DENSE.values[count_up * N + ((ny-1) * cols + i)] = -2;
		A_DENSE.n_nz += 4;
		count_up++;
	}

	// left and right nodes
	size_t count_left = nx +1;
	size_t count_right = 2*(nx) + 1;

	for(int j = 1; j < ny; j++){

		A_DENSE.values[count_left * N + (j * cols + 0)] = 4;
		A_DENSE.values[count_left * N + ((j-1) * cols + 0)] = -1;
		A_DENSE.values[count_left * N + ((j+1) * cols + 0)] = -1;
		A_DENSE.values[count_left * N + (j * cols + 1)] = -2;
		A_DENSE.n_nz += 4;

		count_left = count_left + nx + 1;

		A_DENSE.values[count_right * N + (j * cols + nx)] = 4;
		A_DENSE.values[count_right * N + ((j-1) * cols + nx)] = -1;
		A_DENSE.values[count_right * N + ((j+1) * cols + nx)] = -1;
		A_DENSE.values[count_right * N + (j * cols + nx - 1)] = -2;
		A_DENSE.n_nz += 4;
		count_right = count_right + nx + 1;
	}

	for(int j = 1; j < ny; j++){
		for(int i = 1; i < nx; i++){
			size_t count = j * cols + i;
			A_DENSE.values[count * N + count] = 4;
			A_DENSE.values[count * N + ((j-1) * cols + i)] = -1;
			A_DENSE.values[count * N + ((j+1) * cols + i)] = -1;
			A_DENSE.values[count * N + (j * cols + i - 1)] = -1;
			A_DENSE.values[count * N + (j * cols + i + 1)] = -1;
			A_DENSE.n_nz += 5;
		}
	}
	A_DENSE.n_nz = 0;
	return A_DENSE;
}
Simple_vector rhs_neumann_vector(size_t rows, size_t cols, double dx, double dy){
	Simple_vector rhs_vec;

	rhs_vec.vector_size = rows * cols;
	rhs_vec.n_nz = rhs_vec.vector_size;

	rhs_vec.vector = calloc(rhs_vec.vector_size, sizeof(double));

	//lower-left node

	rhs_vec.vector[0 * cols + 0] = dx * dx * rhs_function(ax, ay) - 2 * dx * dx_boundary_condition(ax, ay) - 2 * dy * dy_boundary_condition(ax, ay);

	//lower-right node

	rhs_vec.vector[0 * cols + nx] = dx * dx *rhs_function(bx, ay) + 2*dx * dx_boundary_condition(bx, ay) - 2*dy * dy_boundary_condition(bx, ay);

	//upper-left node

	rhs_vec.vector[ny * cols + 0] = dx * dx *rhs_function(ax, by) - 2*dx * dx_boundary_condition(ax, by) + 2*dy * dy_boundary_condition(ax, by);

	//upper-right node

	rhs_vec.vector[ny * cols + nx] = dx * dx *rhs_function(bx, by) + 2*dx * dx_boundary_condition(bx, by) + 2*dy * dy_boundary_condition(bx, by);

	//lower and upper nodes

	for(int i = 1; i < nx; i++){
		rhs_vec.vector[0 * cols + i] = dx * dx * rhs_function(ax + dx * i, ay) - 2*dy * dy_boundary_condition(ax + dx * i, ay);
		rhs_vec.vector[ny * cols + i] = dx * dx * rhs_function(ax + dx * i, by) + 2*dy * dy_boundary_condition(ax + dx * i, by);
	}

	// left and right nodes

	for(int j = 1; j < ny; j++){
		rhs_vec.vector[j * cols + 0] = dx * dx * rhs_function(ax, ay + dy * j) - 2*dx * dx_boundary_condition(ax, ay + dy * j);
		rhs_vec.vector[j * cols + nx] = dx * dx * rhs_function(bx, ay + dy * j) + 2*dx * dx_boundary_condition(bx, ay + dy * j);
	}

	//center nodes

	for(int j = 1; j < ny; j++){
		for(int i = 1; i < nx; i++){
			rhs_vec.vector[j * cols + i] = dx * dx * rhs_function(ax + dx * i, ay + dy * j);
		}
	}
	return rhs_vec;
	/*double sum = 0.0;
	for(int j = 0; j < ny + 1; j++){
		for(int i = 0; i < nx + 1; i++){
			sum += rhs_vec.vector[j * cols + i];
		}
	}

	double averege = sum / ((double)(rows) * (double)(cols));

	for(int j = 0; j < ny + 1; j++){
		for(int i = 0; i < nx + 1; i++){
			rhs_vec.vector[j * cols + i] -= averege;
		}
	}
	return rhs_vec;*/
}
Simple_vector analytical_solution_vector(size_t rows, size_t cols, double dx, double dy){
	Simple_vector analytical_vec;

	analytical_vec.vector_size = rows * cols;
	analytical_vec.n_nz = analytical_vec.vector_size;

	analytical_vec.vector = calloc(analytical_vec.vector_size, sizeof(double));

	double sum = 0.0;

	for(int j = 0; j < ny + 1; j++){
		for(int i = 0; i < nx + 1; i++){
			double xi = ax + dx * i, yj = ay + dy * j;
			analytical_vec.vector[j * cols + i] = analytical_solution(xi, yj);
			sum += analytical_vec.vector[j * cols + i];
		}
	}
	double averege = sum / ((double)(rows) * (double)(cols));
	for(int j = 0; j < ny + 1; j++){
		for(int i = 0; i < nx + 1; i++){
			analytical_vec.vector[j * cols + i] -= averege;
		}
	}
	return analytical_vec;
}

void numerical_neumann_fix_solution(Simple_vector *numerical_vec, size_t rows, size_t cols){
	double sum = 0.0;
	for(int j = 0; j < ny + 1; j++){
		for(int i = 0; i < nx + 1; i++){
			sum += numerical_vec->vector[j * cols + i];
		}
	}
	double average = sum / ((double)(rows) * (double)(cols));
	for(int j = 0; j < ny + 1; j++){
		for(int i = 0; i < nx + 1; i++){
			numerical_vec->vector[j * cols + i] -= average;
		}
	}
}
Simple_vector kernel_basis(size_t rows, size_t cols){
	Simple_vector kernel_vec;

	kernel_vec.vector_size = rows * cols;
	kernel_vec.n_nz = kernel_vec.vector_size;

	kernel_vec.vector = malloc(kernel_vec.vector_size * sizeof(double));
	size_t count = 0;
	for(int j = 0; j < cols; j++){
		if(j == 0 || j == cols - 1){
			kernel_vec.vector[count] = 0.25;
			count++;
		}
		else{
			kernel_vec.vector[count] = 0.5;
			count++;
		}
	}
	for(int j = 0; j < (rows - 2); j++){
		for(int i = 0; i < cols; i++){
			if(i == 0 || i == cols - 1){
				kernel_vec.vector[count] = 0.5;
				count++;
			}
			else{
				kernel_vec.vector[count] = 1.0;
				count++;
			}
		}
	}
	
	for(int j = 0; j < cols; j++){
		if(j == 0 || j == cols - 1){
			kernel_vec.vector[count] = 0.25;
			count++;
		}
		else{
			kernel_vec.vector[count] = 0.5;
			count++;
		}
	}

	return kernel_vec;
}

double analytical_solution(double xi, double yj){
	return 0.5 * exp(xi) * exp(yj);
}

double rhs_function(double xi, double yj){
	return - exp(xi) * exp(yj);
}
double dx_boundary_condition(double xi, double yj){
	return 0.5 * exp(xi) * exp(yj);
}
double dy_boundary_condition(double xi, double yj){
	return 0.5 * exp(xi) * exp(yj);
}
double sum_of_all_elemtns_in_vector(Simple_vector *vec){
	double sum = 0.0;
	for(int i = 0; i < vec->vector_size; i++){
		sum += vec->vector[i];
	}
	return sum;
}

void normalize_vector(Simple_vector *vec){
	double sum = 0.0;
	for(int i = 0; i < vec->vector_size; i++){
		sum += vec->vector[i];
	}
	for(int i = 0; i < vec->vector_size; i++){
		vec->vector[i] /= sum;
	}
}