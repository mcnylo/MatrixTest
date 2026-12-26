#include "../include/Mat3.h"
#include <iostream>
#include <memory>
#include <iomanip>
#include <cmath>
#include <numbers>

Mat3::Mat3(std::unique_ptr<Vec3<double>>& x, std::unique_ptr<Vec3<double>>& y, std::unique_ptr<Vec3<double>>& z)
	: x_axis(std::move(x)), y_axis(std::move(y)), z_axis(std::move(z))
{
}

Vec3<double>* Mat3::get_x_axis() const
{
	return x_axis.get();
}

Vec3<double>* Mat3::get_y_axis() const
{
	return y_axis.get();
}

Vec3<double>* Mat3::get_z_axis() const
{
	return z_axis.get();
}

void Mat3::set_x_axis(const Vec3<double>& new_x_axis)
{
	*x_axis = new_x_axis;
}

void Mat3::set_y_axis(const Vec3<double>& new_y_axis)
{
	*y_axis = new_y_axis;
}

void Mat3::set_z_axis(const Vec3<double>& new_z_axis)
{
	*z_axis = new_z_axis;
}

void Mat3::set_transformation(std::unique_ptr<Mat3>& transformed_matrix)
{
	set_x_axis(*transformed_matrix->get_x_axis());
	set_y_axis(*transformed_matrix->get_y_axis());
	set_z_axis(*transformed_matrix->get_z_axis());
}

void Mat3::print_matrix()
{
	std::cout << "\nCURRENT MATRIX\n";
	std::cout << "--------------\n";

	std::cout << std::left;

	std::cout << std::setw(15) << x_axis.get()->get_x()
		<< std::setw(15) << x_axis.get()->get_y()
		<< std::setw(15) << x_axis.get()->get_z()
		<< "\n";

	std::cout << std::setw(15) << y_axis.get()->get_x()
		<< std::setw(15) << y_axis.get()->get_y()
		<< std::setw(15) << y_axis.get()->get_z()
		<< "\n";

	std::cout << std::setw(15) << z_axis.get()->get_x()
		<< std::setw(15) << z_axis.get()->get_y()
		<< std::setw(15) << z_axis.get()->get_z()
		<< "\n";
}

std::unique_ptr<Mat3> Mat3::transpose()
{
	auto curr_x = x_axis.get();
	auto curr_y = y_axis.get();
	auto curr_z = z_axis.get();

	auto new_x_axis = std::make_unique<Vec3<double>>(curr_x->get_x(), curr_y->get_x(), curr_z->get_x());
	auto new_y_axis = std::make_unique<Vec3<double>>(curr_x->get_y(), curr_y->get_y(), curr_z->get_y());
	auto new_z_axis = std::make_unique<Vec3<double>>(curr_x->get_z(), curr_y->get_z(), curr_z->get_z());

	return std::make_unique<Mat3>(new_x_axis, new_y_axis, new_z_axis);
}

double Mat3::determinant()
{
	auto curr_x = x_axis.get();
	auto curr_y = y_axis.get();
	auto curr_z = z_axis.get();

	return curr_x->get_x() * ((curr_y->get_y() * curr_z->get_z()) - (curr_y->get_z() * curr_z->get_y()))
		+ curr_x->get_y() * ((curr_y->get_z() * curr_z->get_x()) - (curr_y->get_x() * curr_z->get_z()))
		+ curr_x->get_z() * ((curr_y->get_x() * curr_z->get_y()) - (curr_y->get_y() * curr_z->get_x()));
}

double Mat3::minor(int row, int column)
{
	const Vec3<double>* vec_one = nullptr;
	const Vec3<double>* vec_two = nullptr;

	double one_one = 0;
	double one_two = 0;
	double two_one = 0;
	double two_two = 0;

	switch (row)
	{
	case 1:
		vec_one = y_axis.get();
		vec_two = z_axis.get();
		break;

	case 2:
		vec_one = x_axis.get();
		vec_two = z_axis.get();
		break;

	case 3:
		vec_one = x_axis.get();
		vec_two = y_axis.get();
		break;

	default:
		return 0;
	}

	switch (column)
	{
	case 1:
		one_one = vec_one->get_y();
		one_two = vec_one->get_z();
		two_one = vec_two->get_y();
		two_two = vec_two->get_z();
		break;

	case 2:
		one_one = vec_one->get_x();
		one_two = vec_one->get_z();
		two_one = vec_two->get_x();
		two_two = vec_two->get_z();
		break;

	case 3:
		one_one = vec_one->get_x();
		one_two = vec_one->get_y();
		two_one = vec_two->get_x();
		two_two = vec_two->get_y();
		break;

	default:
		return 0;
	}

	return (one_one * two_two) - (one_two * two_one);
}

double Mat3::cofactor(int row, int column)
{
	return pow(-1, (row + column)) * minor(row, column);
}

std::unique_ptr<Mat3> Mat3::cofactor_matrix()
{
	auto new_x_axis = std::make_unique<Vec3<double>>(this->cofactor(1, 1), this->cofactor(1, 2), this->cofactor(1, 3));
	auto new_y_axis = std::make_unique<Vec3<double>>(this->cofactor(2, 1), this->cofactor(2, 2), this->cofactor(2, 3));
	auto new_z_axis = std::make_unique<Vec3<double>>(this->cofactor(3, 1), this->cofactor(3, 2), this->cofactor(3, 3));

	return std::make_unique<Mat3>(new_x_axis, new_y_axis, new_z_axis);
}

std::unique_ptr<Mat3> Mat3::inverse()
{
	double det = determinant();

	if (det == 0)
	{
		return nullptr;
	}

	auto cofactor_mat = cofactor_matrix();
	auto transposed_cofactor_mat = cofactor_mat->transpose();

	auto new_x_axis = std::make_unique<Vec3<double>>(transposed_cofactor_mat->get_x_axis()->get_x() / det, transposed_cofactor_mat->get_x_axis()->get_y() / det, transposed_cofactor_mat->get_x_axis()->get_z() / det);
	auto new_y_axis = std::make_unique<Vec3<double>>(transposed_cofactor_mat->get_y_axis()->get_x() / det, transposed_cofactor_mat->get_y_axis()->get_y() / det, transposed_cofactor_mat->get_y_axis()->get_z() / det);
	auto new_z_axis = std::make_unique<Vec3<double>>(transposed_cofactor_mat->get_z_axis()->get_x() / det, transposed_cofactor_mat->get_z_axis()->get_y() / det, transposed_cofactor_mat->get_z_axis()->get_z() / det);

	return std::make_unique<Mat3>(new_x_axis, new_y_axis, new_z_axis);
}

std::unique_ptr<Mat3> Mat3::multiply(const Mat3& other)
{
	auto new_x_axis = std::make_unique<Vec3<double>>(
		(x_axis->get_x() * other.get_x_axis()->get_x()) + (x_axis->get_y() * other.get_y_axis()->get_x()) + (x_axis->get_z() * other.get_z_axis()->get_x()), 
		(x_axis->get_x() * other.get_x_axis()->get_y()) + (x_axis->get_y() * other.get_y_axis()->get_y()) + (x_axis->get_z() * other.get_z_axis()->get_y()), 
		(x_axis->get_x() * other.get_x_axis()->get_z()) + (x_axis->get_y() * other.get_y_axis()->get_z()) + (x_axis->get_z() * other.get_z_axis()->get_z())
	);

	auto new_y_axis = std::make_unique<Vec3<double>>(
		(y_axis->get_x() * other.get_x_axis()->get_x()) + (y_axis->get_y() * other.get_y_axis()->get_x()) + (y_axis->get_z() * other.get_z_axis()->get_x()),
		(y_axis->get_x() * other.get_x_axis()->get_y()) + (y_axis->get_y() * other.get_y_axis()->get_y()) + (y_axis->get_z() * other.get_z_axis()->get_y()),
		(y_axis->get_x() * other.get_x_axis()->get_z()) + (y_axis->get_y() * other.get_y_axis()->get_z()) + (y_axis->get_z() * other.get_z_axis()->get_z())
	);

	auto new_z_axis = std::make_unique<Vec3<double>>(
		(z_axis->get_x() * other.get_x_axis()->get_x()) + (z_axis->get_y() * other.get_y_axis()->get_x()) + (z_axis->get_z() * other.get_z_axis()->get_x()),
		(z_axis->get_x() * other.get_x_axis()->get_y()) + (z_axis->get_y() * other.get_y_axis()->get_y()) + (z_axis->get_z() * other.get_z_axis()->get_y()),
		(z_axis->get_x() * other.get_x_axis()->get_z()) + (z_axis->get_y() * other.get_y_axis()->get_z()) + (z_axis->get_z() * other.get_z_axis()->get_z())
	);

	return std::make_unique<Mat3>(new_x_axis, new_y_axis, new_z_axis);
}

void Mat3::scale(double scale_x, double scale_y, double scale_z)
{
	auto curr_x = get_x_axis();
	auto curr_y = get_y_axis();
	auto curr_z = get_z_axis();

	auto scaled_x_axis = std::make_unique<Vec3<double>>(curr_x->get_x() * scale_x, curr_x->get_y() * scale_x, curr_x->get_z() * scale_x);
	auto scaled_y_axis = std::make_unique<Vec3<double>>(curr_y->get_x() * scale_y, curr_y->get_y() * scale_y, curr_y->get_z() * scale_y);
	auto scaled_z_axis = std::make_unique<Vec3<double>>(curr_z->get_x() * scale_z, curr_z->get_y() * scale_z, curr_z->get_z() * scale_z);

	set_x_axis(*scaled_x_axis);
	set_y_axis(*scaled_y_axis);
	set_z_axis(*scaled_z_axis);
}

void Mat3::scale_along_axis(std::unique_ptr<Vec3<double>>& axis, double scale_factor)
{
	auto n = axis->normalize();

	auto scaled_x_axis = std::make_unique<Vec3<double>>(
		1 + (scale_factor - 1) * (n->get_x() * n->get_x()),
		(scale_factor - 1) * n->get_x() * n->get_y(),
		(scale_factor - 1) * n->get_x() * n->get_z()
	);
	auto scaled_y_axis = std::make_unique<Vec3<double>>(
		(scale_factor - 1) * n->get_x() * n->get_y(),
		1 + (scale_factor - 1) * (n->get_y() * n->get_y()),
		(scale_factor - 1) * n->get_y() * n->get_z()
	);
	auto scaled_z_axis = std::make_unique<Vec3<double>>(
		(scale_factor - 1) * n->get_x() * n->get_z(),
		(scale_factor - 1) * n->get_y() * n->get_z(),
		1 + (scale_factor - 1) * (n->get_z() * n->get_z())
	);

	auto scale_matrix = std::make_unique<Mat3>(scaled_x_axis, scaled_y_axis, scaled_z_axis);

	auto transformed_matrix = this->multiply(*scale_matrix);

	set_transformation(transformed_matrix);
}

void Mat3::rotate_x(double angle)
{
	double cosine = std::cos(angle * std::numbers::pi / 180);
	double sine = std::sin(angle * std::numbers::pi / 180);

	auto rotated_x_axis = std::make_unique<Vec3<double>>(1.0, 0.0, 0.0);
	auto rotated_y_axis = std::make_unique<Vec3<double>>(0.0, cosine, sine);
	auto rotated_z_axis = std::make_unique<Vec3<double>>(0.0, -sine, cosine);

	auto rotate_matrix = std::make_unique<Mat3>(rotated_x_axis, rotated_y_axis, rotated_z_axis);

	auto transformed_matrix = this->multiply(*rotate_matrix);

	set_transformation(transformed_matrix);
}

void Mat3::rotate_y(double angle)
{
	double cosine = std::cos(angle * std::numbers::pi / 180);
	double sine = std::sin(angle * std::numbers::pi / 180);

	auto rotated_x_axis = std::make_unique<Vec3<double>>(cosine, 0.0, -sine);
	auto rotated_y_axis = std::make_unique<Vec3<double>>(0.0, 1.0, 0.0);
	auto rotated_z_axis = std::make_unique<Vec3<double>>(sine, 0.0, cosine);

	auto rotate_matrix = std::make_unique<Mat3>(rotated_x_axis, rotated_y_axis, rotated_z_axis);

	auto transformed_matrix = this->multiply(*rotate_matrix);

	set_transformation(transformed_matrix);
}

void Mat3::rotate_z(double angle)
{
	double cosine = std::cos(angle * std::numbers::pi / 180);
	double sine = std::sin(angle * std::numbers::pi / 180);

	auto rotated_x_axis = std::make_unique<Vec3<double>>(cosine, sine, 0.0);
	auto rotated_y_axis = std::make_unique<Vec3<double>>(-sine, cosine, 0.0);
	auto rotated_z_axis = std::make_unique<Vec3<double>>(0.0, 0.0, 1.0);

	auto rotate_matrix = std::make_unique<Mat3>(rotated_x_axis, rotated_y_axis, rotated_z_axis);

	auto transformed_matrix = this->multiply(*rotate_matrix);

	set_transformation(transformed_matrix);
}

void Mat3::rotate_arbitrary(std::unique_ptr<Vec3<double>>& axis, double angle)
{
	double cosine = std::cos(angle * std::numbers::pi / 180);
	double sine = std::sin(angle * std::numbers::pi / 180);

	auto n = axis->normalize();

	auto rotated_x_axis = std::make_unique<Vec3<double>>(
		(n->get_x() * n->get_x()) * (1 - cosine) + cosine,
		n->get_x() * n->get_y() * (1 - cosine) + n->get_z() * sine,
		n->get_x() * n->get_z() * (1 - cosine) - n->get_y() * sine
	);

	auto rotated_y_axis = std::make_unique<Vec3<double>>(
		n->get_x() * n->get_y() * (1 - cosine) - n->get_z() * sine,
		(n->get_y() * n->get_y()) * (1 - cosine) + cosine,
		n->get_y() * n->get_z() * (1 - cosine) + n->get_x() * sine
	);

	auto rotated_z_axis = std::make_unique<Vec3<double>>(
		n->get_x() * n->get_z() * (1 - cosine) + n->get_y() * sine,
		n->get_y() * n->get_z() * (1 - cosine) - n->get_x() * sine,
		(n->get_z() * n->get_z()) * (1 - cosine) + cosine
	);

	auto rotated_matrix = std::make_unique<Mat3>(rotated_x_axis, rotated_y_axis, rotated_z_axis);

	auto transformed_matrix = this->multiply(*rotated_matrix);

	set_transformation(transformed_matrix);
}