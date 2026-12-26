#pragma once

#include "Vec4.h"
#include <memory>

class Mat4
{
private:
	std::unique_ptr<Vec4<double>> x_axis;
	std::unique_ptr<Vec4<double>> y_axis;
	std::unique_ptr<Vec4<double>> z_axis;
	std::unique_ptr<Vec4<double>> w_axis;

public:
	Mat4(std::unique_ptr<Vec4<double>>& x, std::unique_ptr<Vec4<double>>& y, std::unique_ptr<Vec4<double>>& z, std::unique_ptr<Vec4<double>>& w);

	enum class Space
	{
		LOCAL,
		WORLD
	};

	Vec4<double>* get_x_axis() const;
	Vec4<double>* get_y_axis() const;
	Vec4<double>* get_z_axis() const;
	Vec4<double>* get_w_axis() const;
	void set_x_axis(const Vec4<double>& new_x_axis);
	void set_y_axis(const Vec4<double>& new_y_axis);
	void set_z_axis(const Vec4<double>& new_z_axis);
	void set_w_axis(const Vec4<double>& new_w_axis);
	void set_transformation(std::unique_ptr<Mat4>& transformed_matrix);

	void print_matrix();

	std::unique_ptr<Mat4> transpose();
	double determinant();
	double minor(int row, int column);
	double cofactor(int row, int column);
	std::unique_ptr<Mat4> cofactor_matrix();
	std::unique_ptr<Mat4> inverse();
	std::unique_ptr<Mat4> multiply(const Mat4& other);
	std::unique_ptr<Vec4<double>> multiply_vector(std::unique_ptr<Vec4<double>>& vector);
	void scale(double scale_x, double scale_y, double scale_z);
	void scale_along_axis(std::unique_ptr<Vec4<double>>& axis, double scale_factor);
	void rotate_x(double angle);
	void rotate_y(double angle);
	void rotate_z(double angle);
	void rotate_arbitrary(std::unique_ptr<Vec4<double>>& axis, double angle);
	void translate(std::unique_ptr<Vec4<double>>& axis, enum Space coordinate_space);
	std::unique_ptr<Mat4> orthogonal_project_xy();
	std::unique_ptr<Mat4> orthogonal_project_xz();
	std::unique_ptr<Mat4> orthogonal_project_yz();
	std::unique_ptr<Mat4> orthogonal_project_arbitrary(std::unique_ptr<Vec4<double>>& plane);
	std::unique_ptr<Mat4> perspective_project(double distance);
};