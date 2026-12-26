#include "../include/Mat4.h"
#include "../include/Vec4.h"
#include <iostream>
#include <memory>
#include <cmath>

using namespace std;

int main()
{
	auto cube_point = std::make_unique<Vec4<double>>(1.0, 1.0, 1.0, 1.0);

	std::cout << "Model-Space Cube Point: "; 
	cube_point->print_vector();

	auto x = std::make_unique<Vec4<double>>(1.0, 0.0, 0.0, 0.0);
	auto y = std::make_unique<Vec4<double>>(0.0, 1.0, 0.0, 0.0);
	auto z = std::make_unique<Vec4<double>>(0.0, 0.0, 1.0, 0.0);
	auto w = std::make_unique<Vec4<double>>(10.0, 0.0, 0.0, 1.0);

	auto world_matrix = std::make_unique<Mat4>(x, y, z, w);

	auto world_cube_point = world_matrix->multiply_vector(cube_point);

	std::cout << "\nWorld-Space Cube Point: ";
	world_cube_point->print_vector();

	auto x2 = std::make_unique<Vec4<double>>(1.0, 0.0, 0.0, 0.0);
	auto y2 = std::make_unique<Vec4<double>>(0.0, 1.0, 0.0, 0.0);
	auto z2 = std::make_unique<Vec4<double>>(0.0, 0.0, 1.0, 0.0);
	auto w2 = std::make_unique<Vec4<double>>(10.0, 0.0, -5.0, 1.0);

	auto camera_matrix = std::make_unique<Mat4>(x2, y2, z2, w2);

	// Camera origin
	auto camera_point = std::make_unique<Vec4<double>>(0.0, 0.0, 0.0, 1.0);

	auto world_camera_point = camera_matrix->multiply_vector(camera_point);

	std::cout << "\nWorld-Space Camera Origin Point: ";
	world_camera_point->print_vector();

	auto view_matrix = camera_matrix->inverse();

	auto view_cube_point = view_matrix->multiply_vector(world_cube_point);

	std::cout << "\nView-Space Cube Point (Cube Point Relative to the Camera): ";
	view_cube_point->print_vector();

	return 0;
}
