#pragma once

#include "Vec3.h"
#include <memory>

class Mat3
{
private:
	std::unique_ptr<Vec3<double>> x_axis;
	std::unique_ptr<Vec3<double>> y_axis;
	std::unique_ptr<Vec3<double>> z_axis;

public:
	Mat3(std::unique_ptr<Vec3<double>>& x, std::unique_ptr<Vec3<double>>& y, std::unique_ptr<Vec3<double>>& z);

	Vec3<double>* get_x_axis() const;
	Vec3<double>* get_y_axis() const;
	Vec3<double>* get_z_axis() const;
	void set_x_axis(const Vec3<double>& new_x_axis);
	void set_y_axis(const Vec3<double>& new_y_axis);
	void set_z_axis(const Vec3<double>& new_z_axis);
	void set_transformation(std::unique_ptr<Mat3>& transformed_matrix);

	void print_matrix();

	std::unique_ptr<Mat3> transpose();
	double determinant();
	double minor(int row, int column);
	double cofactor(int row, int column);
	std::unique_ptr<Mat3> cofactor_matrix();
	std::unique_ptr<Mat3> inverse();
	std::unique_ptr<Mat3> multiply(const Mat3& other);
	void scale(double scale_x, double scale_y, double scale_z);
	void scale_along_axis(std::unique_ptr<Vec3<double>>& axis, double scale_factor);
	void rotate_x(double angle);
	void rotate_y(double angle);
	void rotate_z(double angle);
	void rotate_arbitrary(std::unique_ptr<Vec3<double>>& axis, double angle);
};