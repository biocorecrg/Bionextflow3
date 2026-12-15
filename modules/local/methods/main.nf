process METHODS_SECTION {

  label 'process_low'
  container 'ghcr.io/biocorecrg/bionextflow3/biocorecrg_methods:edge'

  input:
  path pipeline_paths, stageAs: "?/*"
  path params_file
  path template
  path nf_core

  script:
  """
    get_doi_from_meta.py -p ./
    addCitationFromYaml.js --input dois.yml --output methods_data.yml 
    pipeline_methods.py -d methods_data.yml -m ${params_file} -t template.yml
 """

  stub:
  """
  touch methods_description_mqc.yml
  """

  output:
  //  path("*_output.yml"), emit: methods_section
  path ("methods_description_mqc.yml"), emit: methods_mqc
}
