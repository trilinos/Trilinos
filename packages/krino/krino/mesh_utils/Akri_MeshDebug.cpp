// Copyright 2002 - 2008, 2010, 2011 National Technology Engineering
// Solutions of Sandia, LLC (NTESS). Under the terms of Contract
// DE-NA0003525 with NTESS, the U.S. Government retains certain rights
// in this software.
//
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

#include <Akri_MeshDebug.hpp>
#include <Akri_StkMeshEntities.hpp>

#include <Akri_DiagWriter.hpp>
#include <Akri_FieldRef.hpp>
#include <stk_mesh/base/MetaData.hpp>
#include <stk_mesh/base/BulkData.hpp>
#include <stk_mesh/base/Selector.hpp>
#include <stk_mesh/base/Part.hpp>
#include <stk_topology/topology.hpp>
#include <stk_util/util/SortAndUnique.hpp>
#include <algorithm>
#include <sstream>
#include <string>
#include <vector>

namespace krino {

//--------------------------------------------------------------------------------

template<typename T>
void debug_write_entity_field_if_present(std::ostream & output, const stk::mesh::BulkData & mesh, const FieldRef field, const stk::mesh::Entity entity)
{
  if (field.entity_rank() == mesh.entity_rank(entity) && field.type_is<T>())
  {
    if (has_field_data(field, entity))
    {
      const auto data = field.data<T>().entity_values(entity);
      const unsigned field_length = field.length();
      if (1 == field_length)
      {
        output << "  Field: " << field.name() << ", state=" << static_cast<int>(field.state()) << ", value=" << data(stk::mesh::ScalarIdx(0)) << "\n";
      }
      else
      {
        output << "  Field: " << field.name() << ", state=" << static_cast<int>(field.state()) << ", values[] = ";
        for (unsigned i = 0; i < field_length; ++i) output << data(stk::mesh::ScalarIdx(i)) << " ";
        output << "\n";
      }
    }
  }
}

static void
debug_entity(std::ostream & output, const stk::mesh::BulkData & mesh, stk::mesh::Entity entity, const bool includeFields)
{
  if (!mesh.is_valid(entity))
  {
    output << "Invalid entity: " << mesh.entity_key(entity) << std::endl;
    return;
  }
  output << mesh.entity_key(entity) << ", parallel owner = " << mesh.parallel_owner_rank(entity) << " \n";
  output << "  Connectivity:" << "\n";
  const stk::mesh::EntityRank end_rank = static_cast<stk::mesh::EntityRank>(mesh.mesh_meta_data().entity_rank_count());
  for (stk::mesh::EntityRank r = stk::topology::BEGIN_RANK; r < end_rank; ++r) {
    unsigned num_rels = mesh.num_connectivity(entity, r);
    stk::mesh::Entity const *rel_entities = mesh.begin(entity, r);
    stk::mesh::ConnectivityOrdinal const *rel_ordinals = mesh.begin_ordinals(entity, r);
    stk::mesh::Permutation const *rel_permutations = mesh.begin_permutations(entity, r);
    for (unsigned i = 0; i < num_rels; ++i) {
      output << " " << mesh.entity_key(rel_entities[i])
         << " @" << rel_ordinals[i];
      if (rel_permutations) output << ":" << (int)rel_permutations[i];
      output << "\n";
    }
  }
  output << "  Parts: ";
  const stk::mesh::PartVector & parts = mesh.bucket(entity).supersets();
  for(stk::mesh::PartVector::const_iterator part_iter = parts.begin(); part_iter != parts.end(); ++part_iter)
  {
    const stk::mesh::Part * const part = *part_iter;
    output << part->name() << " ";
  }
  output << "\n";

  if (includeFields)
  {
    for ( auto && fieldPtr : mesh.mesh_meta_data().get_fields())
    {
      const FieldRef field = *fieldPtr;

      debug_write_entity_field_if_present<double>(output, mesh, field, entity);
      debug_write_entity_field_if_present<int>(output, mesh, field, entity);
      debug_write_entity_field_if_present<uint64_t>(output, mesh, field, entity);
    }
    output << "\n";
  }
}

std::string
debug_entity(const stk::mesh::BulkData & mesh, stk::mesh::Entity entity, const bool includeFields)
{
  std::ostringstream out;
  debug_entity(out, mesh, entity, includeFields);
  return out.str();
}

std::string
debug_entity(const stk::mesh::BulkData & mesh, stk::mesh::Entity entity)
{
  return debug_entity(mesh, entity, false);
}

static void
debug_entity_1line(std::ostream & output, const stk::mesh::BulkData & mesh, stk::mesh::Entity entity, const bool omitSideRank)
{
  if (!mesh.is_valid(entity))
  {
    output << "Invalid entity: " << mesh.entity_key(entity) << "\n";
    return;
  }
  output << mesh.entity_key(entity);
  output << ",  Owner: " << mesh.parallel_owner_rank(entity);
  output << ",  Connectivity: ";
  const stk::mesh::EntityRank end_rank = static_cast<stk::mesh::EntityRank>(mesh.mesh_meta_data().entity_rank_count());
  for (stk::mesh::EntityRank r = stk::topology::BEGIN_RANK; r < end_rank; ++r)
  {
    if (omitSideRank && r == mesh.mesh_meta_data().side_rank())
      continue;
    unsigned num_rels = mesh.num_connectivity(entity, r);
    stk::mesh::Entity const *rel_entities = mesh.begin(entity, r);
    stk::mesh::ConnectivityOrdinal const *rel_ordinals = mesh.begin_ordinals(entity, r);
    for (unsigned i = 0; i < num_rels; ++i) {
      output << " " << mesh.entity_key(rel_entities[i])
         << " @" << rel_ordinals[i] << " ";
    }
  }
  output << ",  Parts: ";
  for(auto&& part : mesh.bucket(entity).supersets())
  {
    output << part->name() << " ";
  }
}

std::string
debug_entity_1line(const stk::mesh::BulkData & mesh, stk::mesh::Entity entity, const bool omitSideRank)
{
  std::ostringstream out;
  debug_entity_1line(out, mesh, entity, omitSideRank);
  return out.str();
}

std::string
debug_mesh(const stk::mesh::BulkData & mesh)
{
  std::ostringstream out;
  for (stk::mesh::EntityRank entityRank = stk::topology::EDGE_RANK; entityRank <= stk::topology::ELEMENT_RANK; ++entityRank)
  {
    for (auto * bucketPtr : mesh.buckets(entityRank))
    {
      for (auto entity : *bucketPtr)
      {
        out << debug_entity_1line(mesh, entity) << "\n";
        for (auto & node : StkMeshEntities{mesh.begin_nodes(entity), mesh.end_nodes(entity)})
          out << "  " << debug_entity_1line(mesh, node) << "\n";
      }
    }
  }
  return out.str();
}

std::string debug_part_changes(const stk::mesh::BulkData & mesh, const stk::mesh::Entity entity, const stk::mesh::PartVector & addParts, const stk::mesh::PartVector & removeParts)
{
  std::ostringstream out;
  out << "Part changes for entity  " << debug_entity_1line(mesh, entity) << "\n";
  const stk::mesh::PartVector & currentParts = mesh.bucket(entity).supersets();
  std::vector<std::string> partNames;
  for (auto * part : addParts)
  {
    if (std::find(currentParts.begin(), currentParts.end(), part) == currentParts.end())
      partNames.push_back(part->name());
  }
  stk::util::sort_and_unique(partNames);

  out << "Add Parts: ";
  for(auto & partName : partNames) out << partName << " ";

  partNames.clear();
  for (auto * part : removeParts)
  {
    if (std::find(currentParts.begin(), currentParts.end(), part) != currentParts.end() &&
        std::find(addParts.begin(), addParts.end(), part) == addParts.end())
      partNames.push_back(part->name());
  }
  stk::util::sort_and_unique(partNames);

  out << "\nRemove Parts: ";
  for(auto & partName : partNames) out << partName << " ";
  out << "\n";
  return out.str();
}

//--------------------------------------------------------------------------------

void debug_print_selector_parts(const stk::mesh::Selector & selector)
{
  stk::mesh::PartVector parts;
  selector.get_parts(parts);
  krinolog << "Selector contains parts: " << stk::diag::push << stk::diag::dendl;
  for(stk::mesh::PartVector::const_iterator it = parts.begin(); it != parts.end(); ++it)
  {
    krinolog << (*it)->name() << stk::diag::dendl;
  }
  krinolog << stk::diag::pop << stk::diag::dendl;
}

} // namespace krino
