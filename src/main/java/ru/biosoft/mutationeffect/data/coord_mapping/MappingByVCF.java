package ru.biosoft.mutationeffect.data.coord_mapping;

import ru.biosoft.mutationeffect.Variant;
import ru.biosoft.mutationeffect.data.Interval;

public class MappingByVCF
{
    public static CoordinateMapping createMapping(Variant[] variations, int chrLength)
    {
    	int altChrLength = chrLength;
    	for( Variant var : variations )
    		altChrLength += var.alt.length()-var.ref.length();

    	CoordinateMappingArray result = new CoordinateMappingArray(new Interval(0, chrLength-1), new Interval(0, altChrLength-1));
    	
    	int prev = 0;
        int altPos = 0;
        for( Variant var : variations )
        {
            for(int j = prev; j < var.pos; j++)
                result.set(j, altPos++);
            if(var.alt.length() == var.ref.length())
                for(int j = var.pos; j < var.pos+var.ref.length(); j++)
                    result.set(j, altPos++);
            else
                altPos += var.alt.length();
            prev = var.pos+var.ref.length();
        }
        for(int i = prev; i < chrLength; i++)
           result.set(i, altPos++);
        
        return result;
    }
}