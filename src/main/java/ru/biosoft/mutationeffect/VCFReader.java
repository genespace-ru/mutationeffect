package ru.biosoft.mutationeffect;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileInputStream;
import java.io.FileReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.List;
import java.util.logging.Logger;
import java.util.zip.GZIPInputStream;

public class VCFReader {
	
	public static List<Variant> loadVariants(File vcfFile, Logger log) throws IOException {
		List<Variant> snps = new ArrayList<>();
		InputStream is = new FileInputStream(vcfFile);
		if(vcfFile.getName().endsWith(".gz"))
			is = new GZIPInputStream(is);
		BufferedReader reader = new BufferedReader(new InputStreamReader(is, StandardCharsets.UTF_8));
		String line;
		int lastId = 0;
		int skipped = 0;
		while((line = reader.readLine()) != null)
		{
			if(line.startsWith("#"))
				continue;
			String[] parts = line.split("\t");
			if(parts.length < 8)
				throw new RuntimeException("Unexpected line in the input VCF: " + line);
			String chr = parts[0];
			int pos = Integer.parseInt(parts[1]);//1-based in VCF
			String id = parts[2];
			String ref = parts[3];
			String alt = parts[4];
			String qual = parts[5];
			String filter = parts[6];
			String info = parts[7];
			
			for(String singleAlt : alt.split(","))
			{
				Variant v = new Variant();
				v.chr = chr;
				v.pos = pos-1;//make it zero based
				v.ref = ref.toUpperCase();
				v.alt = singleAlt.toUpperCase();
				v.id = id;
				v.autoId = ++lastId;
				v.trimPadding();
				String msg = v.validate();
				if(msg != null)
				{
					log.severe("Can not process variant, will be skipped: " + line);
					log.severe(msg);
					skipped++;
					continue;
				}
				snps.add(v);
			}
		}
	
	reader.close();	
	
	if(skipped > 0)
		log.info("Skipped " + skipped + " variants, see error messages above");
		
	return snps;
}

}
