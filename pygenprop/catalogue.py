"""JSON-ready views of Genome Properties flat files."""

from typing import Any, Dict, List

from pygenprop.constants import CATALOGUE_SCHEMA_VERSION
from pygenprop.tree import GenomePropertiesTree


def property_to_dict(genome_property: Any) -> Dict[str, Any]:
    """Return all public catalogue fields used by browse, search and detail views."""
    property_data = genome_property.to_json(as_dict=True)
    property_data.update({
        "threshold": genome_property.threshold,
        "parents": [parent.id for parent in genome_property.parents],
        "children": [child.id for child in genome_property.children],
        "references": [
            {"number": ref.number, "pubmed_id": ref.pubmed_id, "title": ref.title,
             "authors": ref.authors, "journal": ref.journal}
            for ref in genome_property.references
        ],
        "databases": [
            {"title": ref.record_title, "name": ref.database_name, "record_ids": ref.record_ids}
            for ref in genome_property.databases
        ],
        "steps": [
            {
                "number": step.number,
                "name": step.name,
                "required": step.required,
                "functional_elements": [
                    {
                        "id": element.id,
                        "name": element.name,
                        "required": element.required,
                        "evidence": [
                            {"identifiers": evidence.evidence_identifiers,
                             "gene_ontology_terms": evidence.gene_ontology_terms,
                             "sufficient": evidence.sufficient}
                            for evidence in element.evidence
                        ],
                    }
                    for element in step.functional_elements
                ],
            }
            for step in genome_property.steps
        ],
    })
    return property_data


def catalogue_to_dict(tree: GenomePropertiesTree) -> Dict[str, Any]:
    """Return a versioned flat catalogue with enough structure for web screens."""
    return {"schema_version": CATALOGUE_SCHEMA_VERSION,
            "properties": [property_to_dict(prop) for prop in tree]}


def search_properties(tree: GenomePropertiesTree, query: str) -> List[Any]:
    """Case-insensitive substring search across identifier, name and description."""
    needle = query.casefold()
    return [prop for prop in tree if needle in " ".join(
        str(value or "") for value in (prop.id, prop.name, prop.description)
    ).casefold()]
