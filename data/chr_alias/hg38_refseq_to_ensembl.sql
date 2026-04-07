select synonym, seq_region.name from seq_region join coord_system using(coord_system_id) join seq_region_synonym using(seq_region_id) join external_db using(external_db_id) where coord_system.version='GRCh38' and external_db.db_name='RefSeq_genomic' order by 1;

