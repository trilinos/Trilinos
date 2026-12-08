// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#ifndef Akri_AnalyticSurf_h
#define Akri_AnalyticSurf_h

#include <Akri_BoundingBox.hpp>
#include <Akri_Surface.hpp>
#include <Akri_Transformation.hpp>

#include <memory>

#include <stk_math/StkVector.hpp>
#include <Akri_String_Function_Expression.hpp>
#include <Akri_ML_Models.hpp>

namespace stk { namespace mesh { class BulkData; } }
namespace stk { namespace mesh { struct Entity; } }
namespace stk { namespace mesh { class MetaData; } }
namespace stk { namespace mesh { class Selector; } }

namespace krino {

class Cylinder: public SurfaceThatDoesntTakeAdvantageOfNarrowBandAndThereforeHasCorrectSign {
public:
  Cylinder(const stk::math::Vector3d endPt1,  // first endpoint of axis
           const stk::math::Vector3d endPt2,  // second endpoint of axis
           const double radius,
           const int sign=1);

  virtual ~Cylinder() {}

  virtual Surface_Type type() const override { return CYLINDER; }
  virtual size_t storage_size() const override { return sizeof(Cylinder); }

  virtual double point_signed_distance(const stk::math::Vector3d &x) const override;
  virtual bool can_approximate_closest_point_normal() const override { return true; }
  virtual stk::math::Vector3d closest_point_normal(const stk::math::Vector3d &x) const override;
  void insert_into(BoundingBox & bbox) const override { bbox.accommodate(myBoundingBox); }
  bool does_intersect(const BoundingBox & bbox) const override { return bbox.intersects(myBoundingBox); }
  virtual bool has_edges() const override { return true; }

private:
  stk::math::Vector3d outward_closest_point_normal(const stk::math::Vector3d &x) const;
  void set_axis_and_bounding_box();

  stk::math::Vector3d myEndPt1;
  stk::math::Vector3d myEndPt2;
  double myRadius;
  int myDistSign;

  double myLength;

  // unit vector in direction of axis.
  stk::math::Vector3d myAxis;
  BoundingBox myBoundingBox;
};

class Sphere: public SurfaceThatDoesntTakeAdvantageOfNarrowBandAndThereforeHasCorrectSign {
public:
  Sphere(const stk::math::Vector3d & center,
	 const double radius,
         const int sign = 1);

  virtual ~Sphere() {}

  virtual Surface_Type type() const override { return SPHERE; }
  virtual size_t storage_size() const override { return sizeof(Sphere); }

  virtual double point_signed_distance(const stk::math::Vector3d &x) const override;
  virtual bool can_approximate_closest_point_normal() const override { return true; }
  virtual stk::math::Vector3d closest_point_normal(const stk::math::Vector3d &x) const override;
  void insert_into(BoundingBox & bbox) const override;
  bool does_intersect(const BoundingBox & bbox) const override;
  std::string output() const override;

private:
  int myDistSign;
  stk::math::Vector3d myCenter;
  double myRadius;
};

// The rotationVec of an Ellipsoid or Cuboid turns it about its center: it is a rotation vector, along
// the axis with length the angle in radians, by the right hand rule (see Quaternion).  An empty or
// zero rotationVec leaves its axes along x, y and z.
class Ellipsoid : public SurfaceThatDoesntTakeAdvantageOfNarrowBandAndThereforeHasCorrectSign {
public:
  Ellipsoid(
      const std::vector<double> & center,
      const std::vector<double> & semiAxes,
      const std::vector<double> & rotationVec,
      const int sign);

  virtual ~Ellipsoid() {}

  virtual Surface_Type type() const override { return ELLIPSOID; }
  virtual size_t storage_size() const override { return sizeof(Ellipsoid); }

  virtual double point_signed_distance(const stk::math::Vector3d &x) const override;
  void insert_into(BoundingBox & bbox) const override { bbox.accommodate(myBoundingBox); }
  bool does_intersect(const BoundingBox & bbox) const override { return bbox.intersects(myBoundingBox); }

private:
  void set_bounding_box();
  int mySign;

  //center of ellipsoid
  stk::math::Vector3d myCenter;

  stk::math::Vector3d mySemiAxes;
  double myCharacteristicRadius;
  std::unique_ptr<Quaternion> myRotation;
  BoundingBox myBoundingBox;
};

// See Ellipsoid for the rotationVec.
class Cuboid: public SurfaceThatDoesntTakeAdvantageOfNarrowBandAndThereforeHasCorrectSign {
public:
  Cuboid(const stk::math::Vector3d & center,
      const stk::math::Vector3d & dimensions,
      const int sign = 1) : Cuboid(center, dimensions, stk::math::Vector3d::ZERO, sign) {}
  Cuboid(const stk::math::Vector3d & center,
    const stk::math::Vector3d & dimensions,
    const stk::math::Vector3d & rotationVec,
    const int sign = 1);

  virtual ~Cuboid() {}

  virtual Surface_Type type() const override { return CUBOID; }
  virtual size_t storage_size() const override { return sizeof(Cuboid); }

  virtual double point_signed_distance(const stk::math::Vector3d &x) const override;
  virtual void insert_into(BoundingBox & bbox) const override { bbox.accommodate(myBoundingBox); }
  virtual bool does_intersect(const BoundingBox & bbox) const override { return bbox.intersects(myBoundingBox); }
  void fill_triangle_intersection_parametric_coordinates(const std::array<stk::math::Vector3d,3> & faceNodes, std::vector<stk::math::Vector3d> & intParamCoords) const override;
  void fill_tetrahedon_intersection_parametric_coordinates(const std::array<stk::math::Vector3d,4> & tetNodes, std::vector<stk::math::Vector3d> & intParamCoords) const override;
  void fill_segment_crossings(const stk::math::Vector3d & pt0,
      const stk::math::Vector3d & pt1,
      const double edgeCrossingTol,
      std::vector<double> & crossingPositions) const override;

  virtual bool has_corners() const override { return true; }
  virtual bool has_edges() const override { return true; }

  stk::math::Vector3d vertex_location(const unsigned i) const;

private:
  void set_bounding_box();
  int mySign;
  stk::math::Vector3d myCenter;
  stk::math::Vector3d myHalfDimensions;
  std::unique_ptr<Quaternion> myRotation;
  BoundingBox myBoundingBox;
};

class Plane: public SurfaceThatDoesntTakeAdvantageOfNarrowBandAndThereforeHasCorrectSign {
public:
  Plane(const stk::math::Vector3d & normal,
    const double offset) : Plane(normal, offset, 1.) {}
  Plane(const stk::math::Vector3d & normal,
    const double offset,
    const double multiplier);
  Plane(const stk::math::Vector3d & normal,
      const stk::math::Vector3d & point,
      const double multiplier);
  // Plane placed at a fraction of the extent of the mesh along its normal, which is not known until
  // the mesh is read: its offset is set later by set_offset_from_extent().
  static std::shared_ptr<Plane> at_fraction_of_extent(const stk::math::Vector3d & normal,
      const double fractionOfExtent,
      const double multiplier);

  virtual ~Plane() {}

  const stk::math::Vector3d & normal() const { return myNormal; }
  bool needs_offset_from_extent() const { return myNeedsOffsetFromExtent; }
  double fraction_of_extent() const { return myFractionOfExtent; }
  // Set the offset so the plane is at fraction_of_extent() between minDot and maxDot, the minimum and
  // maximum of normal().x over the mesh.
  void set_offset_from_extent(const double minDot, const double maxDot);
  double offset() const { return myOffset; }

  virtual Surface_Type type() const override { return PLANE; }
  virtual size_t storage_size() const override { return sizeof(Plane); }

  virtual double point_signed_distance(const stk::math::Vector3d &x) const override;
  void insert_into(BoundingBox & bbox) const override;
  bool does_intersect(const BoundingBox & bbox) const override;

private:
  double myMultiplier;

  stk::math::Vector3d myNormal;       //unit normal to plane
  double myOffset;       //eq of plane is 0 = offset + normal \dot x
  bool myNeedsOffsetFromExtent{false};
  double myFractionOfExtent{0.};
};

class Point: public SurfaceThatDoesntTakeAdvantageOfNarrowBandAndThereforeHasCorrectSign {
public:
  Point(const stk::math::Vector3d & coords);

  virtual ~Point() {}

  virtual Surface_Type type() const override { return POINT; }
  virtual size_t storage_size() const override { return sizeof(Point); }

  virtual double point_signed_distance(const stk::math::Vector3d &x) const override;
  void insert_into(BoundingBox & bbox) const override;
  bool does_intersect(const BoundingBox & bbox) const override;

private:
  stk::math::Vector3d my_coords;
};

class Random : public SurfaceThatDoesntTakeAdvantageOfNarrowBandAndThereforeHasCorrectSign {
public:
  Random(const unsigned long seed);

  virtual ~Random() {}

  virtual Surface_Type type() const override { return RANDOM; }
  virtual size_t storage_size() const override { return sizeof(Random); }
  virtual void prepare_to_compute(const double /*time*/, const BoundingBox & /*point_bbox*/, const double truncation_length) override
  {
    if (truncation_length > 0.0) my_amplitude = truncation_length;
  }

  virtual double point_signed_distance(const stk::math::Vector3d &x) const override;
  void insert_into(BoundingBox & bbox) const override;
  bool does_intersect(const BoundingBox & bbox) const override;
  unsigned long get_seed() const { return iseed; }

private:
  mutable unsigned long iseed;
  double my_amplitude;

  double my_rand() const { iseed = (1664525L*iseed + 1013904223L) & 0xffffffff;
                  return( ((double) iseed) / ((double) 0xffffffff) ); }
  void my_srand(unsigned int seed) const {iseed = seed;}
};

// The level set given by an expression of x, y, z and t, at the time given to prepare_to_compute (0
// before that).
class LevelSet_String_Function: public SurfaceThatDoesntTakeAdvantageOfNarrowBandAndThereforeHasCorrectSign {
public:
  LevelSet_String_Function(const std::string & expression);

  virtual ~LevelSet_String_Function() {}

  virtual Surface_Type type() const override { return STRING_FUNCTION; }
  virtual size_t storage_size() const override { return sizeof(LevelSet_String_Function); }

  virtual void prepare_to_compute(const double time, const BoundingBox & /*point_bbox*/, const double /*truncation_length*/) override { myTime = time; }
  virtual bool changes_with_time() const override { return myExpression.uses_time(); }
  virtual double point_signed_distance(const stk::math::Vector3d &x) const override;
  void insert_into(BoundingBox & bbox) const override { bbox.accommodate(myBoundingBox); }
  bool does_intersect(const BoundingBox & bbox) const override { return bbox.intersects(myBoundingBox); }

  void set_bounding_box(const BoundingBox & bbox) { myBoundingBox = bbox; }

private:
  String_Function_Expression myExpression;
  BoundingBox myBoundingBox;
  double myTime{0.};
};

class Implicit_Neural_Representation: public SurfaceThatDoesntTakeAdvantageOfNarrowBandAndThereforeHasCorrectSign {
public:
  Implicit_Neural_Representation(const std::string & modelBaseName);

  virtual ~Implicit_Neural_Representation() {}

  virtual Surface_Type type() const override { return INR; }
  virtual size_t storage_size() const override { return sizeof(Implicit_Neural_Representation); }

  virtual double point_signed_distance(const stk::math::Vector3d &x) const override;

  virtual bool can_approximate_closest_point_normal() const override { return myModelWithGradient.is_enabled(); }
  stk::math::Vector3d closest_point_normal(const stk::math::Vector3d &coord) const override;

private:
  ML_Model myModel;
  ML_Model_with_Gradient<3> myModelWithGradient;
};


} // namespace krino

#endif // Akri_AnalyticSurf_h
