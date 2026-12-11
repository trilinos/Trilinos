// @HEADER
// *****************************************************************************
//               Rapid Optimization Library (ROL) Package
//
// Copyright 2014 NTESS and the ROL contributors.
// SPDX-License-Identifier: BSD-3-Clause
// *****************************************************************************
// @HEADER

#include "ROL_ParameterList.hpp"
#include <iostream>


int main( int argc, char* argv[] ) {

  auto os_ptr = ROL::makeStreamPtr(std::cout, argc);
  auto& os = *os_ptr;
  int errorFlag = 0;

  using ROL::detail::operator<<;

  try {

    auto parlist = ROL::ParameterList();

 
    auto& genlist = parlist.sublist("General");
    genlist.set("Inexact Objective Function",false);
    genlist.set("Inexact Gradient",false);
    genlist.set("Inexact Hessian-Times-A-Vector",false);

    {
      std::vector<int> ivalues = { 1,2,3,4 };
      std::string key = "Example Integer Values";
      genlist.set(key,ivalues);
//      auto value = genlist.get<std::vector<int>>(key);
      auto value = ROL::getArrayFromStringParameter<int>(genlist,key);
      os << key << " = " << value << std::endl;
    }

    auto& secant = genlist.sublist("Secant");
    secant.set("Type","Limited-Memory BFGS");
    secant.set("Use as Preconditioner",true);
    secant.set("Use as Hessian",false);
    secant.set("Maximum Storage",10);
    
    auto& krylov = genlist.sublist("Krylov");
    {
      std::string key("Iteration Limit");
      auto maxit = krylov.get(key,10);
      os << key << " = " << maxit << std::endl;
    }

  krylov.set("Type","Conjugate Gradients");
    krylov.set("Absolute Tolerance",1.e-4);
    krylov.set("Relative Tolerance",1.e-2);
    krylov.set("Iteration Limit",100);

   
    auto& step = parlist.sublist("Step");
    auto& ls = step.sublist("Line Search");
    ls.set("Function Evaluation Limit", 20);
    ls.set("Sufficient Decrease Tolerance", 1.e-4);

    auto& dm = ls.sublist("Descent Method");
    dm.set("Type","Newton-Krylov");

    auto& cc = ls.sublist("Curvature Condition");
    cc.set("Type","Strong Wolfe Conditions");
    cc.set("General Parameter","0.9");
    cc.set("Generalized Wolfe Parameter","0.6");

    auto& lsm = ls.sublist("Line-Search Method");
    lsm.set("Type","Cubic Interpolation");
    lsm.set("Backtracking Rate","0.5");

    {
      std::string key("Iteration Limit");
      auto maxit = krylov.get<int>(key,10);
      os << key << " = " << maxit << std::endl;
    }
//    {
//      std::string key("Type");
//      auto type = krylov.get<std::string>(key);
//      os << key << " = " << type << std::endl;
//    }

   
    os << parlist; 

    // Test swap of PList
    {
      auto plist1 = ROL::detail::PList<int>{};
      constexpr auto expected_int_1 = 42;
      plist1.set("my-int", expected_int_1);

      auto plist2 = ROL::detail::PList<int>{};
      constexpr auto expected_int_2 = 13;
      plist2.set("my-int", expected_int_2);

      // Friend swap
      swap(plist1, plist2);

      errorFlag += plist1.get("my-int") == expected_int_2 ? 0 : 1;
      errorFlag += plist2.get("my-int") == expected_int_1 ? 0 : 1;

      // Templated swap
      ROL::detail::swapPList(plist1, plist2);

      errorFlag += plist1.get("my-int") == expected_int_1 ? 0 : 1;
      errorFlag += plist2.get("my-int") == expected_int_2 ? 0 : 1;
    }
    // Test swap of ParameterList
    {
      constexpr auto plist1_level = 1;
      auto plist1 = ROL::ParameterList{plist1_level};
      constexpr auto expected_bool = true;
      plist1.set<bool>("my-bool", expected_bool);
      constexpr auto expected_int = 42;
      plist1.set<int>("my-int", expected_int);
      constexpr auto expected_double = 0.5;
      plist1.set<double>("my-double", expected_double);
      const auto expected_string = std::string{"a string"};
      plist1.set<std::string>("my-string", expected_string);

      constexpr auto plist2_level = 2;
      auto plist2 = ROL::ParameterList{plist2_level};
      const auto expected_vector_int = std::vector<int>{1, 2, 3};
      plist2.set<std::vector<int>>("my-vector-int", expected_vector_int);
      const auto expected_vector_double = std::vector<double>{-1.0, 4.5};
      plist2.set<std::vector<double>>("my-vector-double", expected_vector_double);
      const auto expected_vector_string = std::vector<std::string>{"one", "fish", "two", "fish"};
      plist2.set<std::vector<std::string>>("my-vector-string", expected_vector_string);

      os << "Before swap: \nplist 1: \n" << plist1 << "\nplist 2:\n" << plist2 << "\n";
      swap(plist1, plist2);
      os << "After swap: \nplist 1: \n" << plist1 << "\nplist 2:\n" << plist2 << "\n";

      errorFlag += plist1.get_level() == plist2_level ? 0 : 1;
      errorFlag += plist2.get_level() == plist1_level ? 0 : 1;

      errorFlag += plist2.get<bool>("my-bool") == expected_bool ? 0 : 1;
      errorFlag += plist2.get<int>("my-int") == expected_int ? 0 : 1;
      errorFlag += plist2.get<double>("my-double") == expected_double ? 0 : 1;
      errorFlag += plist2.get<std::string>("my-string") == expected_string ? 0 : 1;

      errorFlag += plist1.get<std::vector<int>>("my-vector-int") == expected_vector_int ? 0 : 1;
      errorFlag += plist1.get<std::vector<double>>("my-vector-double") == expected_vector_double ? 0 : 1;
      errorFlag += plist1.get<std::vector<std::string>>("my-vector-string") == expected_vector_string ? 0 : 1;

      // Use sublists
      {
        auto plist3 = ROL::ParameterList{plist1_level};
        plist3.sublist("my-sublist") = plist1;

        auto plist4 = ROL::ParameterList{plist2_level};
        plist4.sublist("my-sublist-1").sublist("my-sublist-2") = plist2;

        os << "Before swap: \nplist 3: \n" << plist3 << "\nplist 4:\n" << plist4 << "\n";
        swap(plist3, plist4);
        os << "After swap: \nplist 3: \n" << plist3 << "\nplist 4:\n" << plist4 << "\n";

        errorFlag += plist3.isSublist("my-sublist-1") ? 0 : 1;
        errorFlag += plist3.sublist("my-sublist-1").isSublist("my-sublist-2") ? 0 : 1;
        errorFlag += plist4.isSublist("my-sublist") ? 0 : 1;
      }
    }

    // Test copy assignment
    {
      constexpr auto plist1_level = 3;
      auto plist1 = ROL::ParameterList{plist1_level};
      constexpr auto expected_int = 42;
      plist1.set<int>("my-int", expected_int);
      constexpr auto expected_double = 2.5;
      plist1.sublist("my-sublist").set<double>("my-double", expected_double);

      auto plist2 = ROL::ParameterList{};
      os << "Before assignment: plist 1: \n" << plist1 << "\nplist 2: \n" << plist2;
      plist2 = plist1;
      os << "After assignment: plist 1: \n" << plist1 << "\nplist 2: \n" << plist2;

      errorFlag += plist1.get_level() == plist1_level ? 0 : 1;
      errorFlag += plist2.get_level() == plist1_level ? 0 : 1;

      errorFlag += plist1.get<int>("my-int") == expected_int ? 0 : 1;
      errorFlag += plist2.get<int>("my-int") == expected_int ? 0 : 1;
      errorFlag += plist1.isSublist("my-sublist") ? 0 : 1;
      errorFlag += plist2.isSublist("my-sublist") ? 0 : 1;
      errorFlag += plist1.sublist("my-sublist").get<double>("my-double") == expected_double ? 0 : 1;
      errorFlag += plist2.sublist("my-sublist").get<double>("my-double") == expected_double ? 0 : 1;
    }

    // Test move ctor
    {
      constexpr auto plist1_level = 2;
      auto plist1 = ROL::ParameterList{plist1_level};
      const auto expected_string = std::string{"hi"};
      plist1.set<std::string>("my-string", expected_string );
      const auto expected_vector_double = std::vector<double>{-1.5, 1.5};
      plist1.sublist("my-sublist").set<std::vector<double>>("my-vector-double", expected_vector_double);

      os << "Before move: plist 1: \n" << plist1 << "\n";
      auto plist2 = std::move(plist1);
      os << "After assignment: plist 2: \n" << plist2 << "\n";

      errorFlag += plist2.get_level() == plist1_level ? 0 : 1;

      errorFlag += plist2.get<std::string>("my-string") == expected_string ? 0 : 1;
      errorFlag += plist2.isSublist("my-sublist") ? 0 : 1;
      errorFlag += plist2.sublist("my-sublist").get<std::vector<double>>("my-vector-double") == expected_vector_double ? 0 : 1;
    }

  } catch( std::exception& e ) {
    errorFlag = -1000;
    os << e.what() << std::endl;
  };
  
  if( errorFlag ) std::cout << "End Result: TEST FAILED\n";
  else            std::cout << "End Result: TEST PASSED\n"; 

  return 0;
}

