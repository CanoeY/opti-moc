#ifndef MOCOTF_POINT_H
#define MOCOTF_POINT_H

#include <math.h>
#include <sstream>

namespace mocotf
{

  /**
   * @class Point Point.h "src/Point.h"
   * @brief Class to represent a 2D/3D point in space.
   */
  class Point
  {

  private:
    /** The Point's xyz coordinates */
    FP_PRECISION _xyz[3];

  public:
    void setCoords(const FP_PRECISION x, const FP_PRECISION y, const FP_PRECISION z = 0.0);
    FP_PRECISION getX() const;
    FP_PRECISION getY() const;
    FP_PRECISION getZ() const;
    FP_PRECISION *getXYZ();
    void setX(const FP_PRECISION x);
    void setY(const FP_PRECISION y);
    void setZ(const FP_PRECISION z);
    FP_PRECISION distance(const FP_PRECISION x, const FP_PRECISION y, const FP_PRECISION z) const;
    FP_PRECISION distanceToPoint(const Point *point);
    void copyCoords(Point *point);
    std::string toString();
    void setXYZ(FP_PRECISION *xyz);
  };

  /**
   * @brief Initializes a Point with two-dimensional coordinates.
   * @param x x-coordinate
   * @param y y-coordinate
   * @param z z-coordinate
   */
  inline void Point::setCoords(const FP_PRECISION x, const FP_PRECISION y, const FP_PRECISION z)
  {
    _xyz[0] = x;
    _xyz[1] = y;
    _xyz[2] = z;
  }

  /**
   * @brief Returns this Point's x-coordinate.
   * @return the x-coordinate
   */
  inline FP_PRECISION Point::getX() const
  {
    return _xyz[0];
  }

  /**
   * @brief Returns this Point's y-coordinate.
   * @return the y-coordinate
   */
  inline FP_PRECISION Point::getY() const
  {
    return _xyz[1];
  }

  /**
   * @brief Returns this Point's z-coordinate.
   * @return the z-coordinate
   */
  inline FP_PRECISION Point::getZ() const
  {
    return _xyz[2];
  }

  /**
   * @brief Returns this Point's coordinates.
   * @return the xyz coordinates
   */
  inline FP_PRECISION *Point::getXYZ()
  {
    return _xyz;
  }

  /**
   * @brief Set the Point's x-coordinate.
   * @param x the new x-coordinate
   */
  inline void Point::setX(const FP_PRECISION x)
  {
    _xyz[0] = x;
  }

  /**
   * @brief Set the Point's y-coordinate.
   * @param y the new y-coordinate
   */
  inline void Point::setY(const FP_PRECISION y)
  {
    _xyz[1] = y;
  }

  /**
   * @brief Set the Point's z-coordinate.
   * @param z the new z-coordinate
   */
  inline void Point::setZ(const FP_PRECISION z)
  {
    _xyz[2] = z;
  }

  /**
   * @brief Set the Point's x, y and z-coordinates.
   * @param xyz array with the three coordinates
   */
  inline void Point::setXYZ(FP_PRECISION *xyz)
  {
    _xyz[0] = xyz[0];
    _xyz[1] = xyz[1];
    _xyz[2] = xyz[2];
  }

  /**
   * @brief Compute the distance from this Point to another Point of interest.
   * @param x the x-coordinate of the Point of interest
   * @param y the y-coordinate of the Point of interest
   * @param z the z-coordinate of the Point of interest
   * @return distance to the Point of interest
   */
  inline FP_PRECISION Point::distance(const FP_PRECISION x, const FP_PRECISION y, const FP_PRECISION z) const
  {
    FP_PRECISION deltax = _xyz[0] - x;
    FP_PRECISION deltay = _xyz[1] - y;
    FP_PRECISION deltaz = _xyz[2] - z;
    return sqrt(deltax * deltax + deltay * deltay + deltaz * deltaz);
  }

  /**
   * @brief Compute the distance from this Point to another Point of interest.
   * @param point a pointer to the Point of interest
   * @return distance to the Point of interest
   */
  inline FP_PRECISION Point::distanceToPoint(const Point *point)
  {
    FP_PRECISION deltax = _xyz[0] - point->getX();
    FP_PRECISION deltay = _xyz[1] - point->getY();
    FP_PRECISION deltaz = _xyz[2] - point->getZ();
    return sqrt(deltax * deltax + deltay * deltay + deltaz * deltaz);
  }

  /**
   * @brief Copy the coordinates from another point.
   * @param point a pointer to the Point that has the coordinates of interest
   */
  inline void Point::copyCoords(Point *point)
  {
    _xyz[0] = point->getX();
    _xyz[1] = point->getY();
    _xyz[2] = point->getZ();
  }

}

#endif // MOCOTF_POINT_H
