#=
module SimilarityFieldObjects

# load required modules
using DataFrames
# local modules
using COIDataStructures
using SupportFunctions

# export functions and structures
export SimilarityFields
=#

##########################
###                    ###
###    BUILD MODULE    ###
###                    ###
##########################

##  structure to track similarity fields
struct SimilarityFields

    table_similarity_fields::DataFrame
    table_similarity_fields_group_id::DataFrame
    attribute_similarity_fields_group_id::AttributeTable
    add_new_sum_fields::Bool
    dict_dataset_to_raw_fields::Dict{Symbol, Array{Symbol, 1}}
    dict_raw_fields_to_similarity_fields::Dict{Symbol, Symbol}
    dict_similarity_fields_to_raw_fields::Dict{Symbol, Array{Symbol, 1}}
    field_pop_total::Symbol
    field_pop_total_flag::Symbol

    function SimilarityFields(table_similarity_fields::DataFrame, table_similarity_fields_group_id::DataFrame)

        ##############################
        #    CHECK SPECIFICATIONS    #
        ##############################

        # check fields in table_similarity_fields
        check_fields!(table_similarity_fields, [:dataset, :field])
        check_fields!(table_similarity_fields_group_id, [:similarity_fields_group_id, :field_code_prefix, :count_units, :census_level, :weight_range_min, :weight_range_max, :weight_range_nominal])

        # check for aggregation field definition--if it doesn't exist, create it
        check_agg = check_fields!(table_similarity_fields, [:field_agg]; throw_error_q = false)
        table_similarity_fields[!, :field_agg] = !check_agg ? table_similarity_fields[!, :field] : table_similarity_fields[!, :field_agg]
        add_new_sum_fields = !(table_similarity_fields[!, :field_agg] == table_similarity_fields[!, :field])
        table_similarity_fields = sort(unique(table_similarity_fields), [:dataset, :field_agg, :field])

        # check for a total population in field_agg
        field_pop_total_flag = :POP_TOTAL
        field_pop_total = ("$(field_pop_total_flag)" in table_similarity_fields[:, :field_agg]) ? field_pop_total_flag : nothing

        ##########################
        #    BUILD COMPONENTS    #
        ##########################

        # attribute table
        attribute_similarity_fields_group_id = AttributeTable(table_similarity_fields_group_id, :similarity_fields_group_id, Array{Symbol, 1}())

        # build a dictionary of similarity fields by type
        dict_similarity_fields_to_raw_fields = build_dict(table_similarity_fields[:, [:field_agg, :field]]; type_in = Symbol, type_out = Symbol, force_array_image_q = true)
        dict_raw_fields_to_similarity_fields = build_dict(table_similarity_fields[:, [:field, :field_agg]]; type_in = Symbol, type_out = Symbol)
        dict_dataset_to_raw_fields = build_dict(table_similarity_fields[:, [:dataset, :field]]; type_in = Symbol, type_out = Symbol, force_array_image_q = true)

        #
        return new(
            table_similarity_fields,
            table_similarity_fields_group_id,
            attribute_similarity_fields_group_id,
            add_new_sum_fields,
            dict_dataset_to_raw_fields,
            dict_raw_fields_to_similarity_fields,
            dict_similarity_fields_to_raw_fields,
            field_pop_total,
            field_pop_total_flag
        )
    end
end


#end
